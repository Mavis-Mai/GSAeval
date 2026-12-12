"""Common annotation, reading-frame and library I/O for CSQ."""
import csv
import gzip
import hashlib
import os
import re
import sys
import tempfile
from collections import defaultdict
from contextlib import contextmanager
from pathlib import Path
from urllib.parse import unquote

from Bio.Seq import Seq

VERSIONS = ("legacy", "1.1", "1.2", "2.0")
DEFAULT_VERSION = "1.1"
# Bump when changing the on-disk representation or computation.
CACHE_VERSION = 3
DNA = re.compile("[ACGTRYSWKMBDHVN]+")
COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


def add_version(parser):
    parser.add_argument("--algorithm-version", choices=VERSIONS, default=DEFAULT_VERSION,
                        help="legacy, 1.1 corrected inputs, 1.2 top-k matching, 2.0 evolutionary diagnostics")


def fingerprint(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(4 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


@contextmanager
def atomic_text(filename):
    path = Path(filename)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent,
                                     prefix="." + path.name, delete=False) as handle:
        tmp = Path(handle.name)
        try:
            yield handle
            handle.close()
            os.replace(tmp, path)
        finally:
            tmp.unlink(missing_ok=True)


def open_text(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    return opener(path, "rt", encoding="utf-8")


def reverse_complement(sequence):
    return sequence.upper().translate(COMPLEMENT)[::-1]


def translated(sequence, phase=0):
    dna = sequence.upper().replace("U", "T")[phase:]
    dna = dna[:len(dna) - len(dna) % 3]
    return str(Seq(dna).translate()).removesuffix("*").replace("*", "X")


def protein(record):
    if "protein" in record:
        return record["protein"]
    return translated("".join(record["seq"]), record["cds"][0][0])


def attributes(text):
    # Split literal GFF3 list separators before decoding escaped commas.
    result = {}
    for field in text.strip().strip(";").split(";"):
        field = field.strip()
        if not field:
            continue
        match = re.match(r'([^\s=]+)(?:\s*=\s*|\s+)(.*)', field)
        if match:
            key, value = match.groups()
            result[key.lower()] = value.strip().strip('"')
    return result


def annotation(path, include_exons=False):
    """Read GFF3 ID/Parent or GTF transcript_id/gene_id in any feature order."""
    genes, mapping, segments, bad = {}, defaultdict(dict), defaultdict(list), {}
    transcripts, declared_genes, conflicts = {}, {}, set()
    with open_text(path) as handle:
        for n, line in enumerate(handle, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t", 8)
            if len(fields) != 9:
                raise ValueError(f"{path}:{n}: expected nine GFF/GTF columns")
            chrom, _, feature, start, end, _, strand, phase, text = fields
            kind = feature.lower()
            if kind not in {"gene", "mrna", "transcript", "cds", "exon"} and not kind.endswith("rna"):
                continue
            attrs = attributes(text)
            if kind == "gene":
                gene = attrs.get("id") or attrs.get("gene_id") or attrs.get("locus_tag")
                if gene:
                    gene = unquote(gene)
                    locus = (chrom, strand, start, end)
                    if gene in declared_genes and declared_genes[gene] != locus:
                        conflicts.add(gene)
                    declared_genes[gene] = locus
                    genes[gene] = None
                continue
            parents = [unquote(p.strip()) for p in attrs.get("parent", "").split(",") if p.strip()]
            tid = attrs.get("transcript_id") or attrs.get("transcriptid") or attrs.get("transcript")
            gid = attrs.get("gene_id") or attrs.get("geneid") or attrs.get("locus_tag") or attrs.get("gene")
            if kind == "transcript" or kind.endswith("rna"):
                tid = attrs.get("id") or tid
                if not tid:
                    print(f"[annotation] {path}:{n}: transcript without ID", file=sys.stderr)
                    continue
                tid = unquote(tid)
                if tid in transcripts:
                    bad[tid] = f"duplicate transcript ID at line {n}"
                transcripts[tid] = (chrom, strand)
                declared = parents or ([unquote(gid)] if gid else [])
                if declared and mapping[tid] and not set(mapping[tid]).issubset(declared):
                    bad[tid] = "conflicting gene IDs"
                if declared:
                    mapping[tid] = dict.fromkeys(declared)
                else:
                    mapping.setdefault(tid, {})
                continue
            ids = parents or ([unquote(tid)] if tid else [])
            if not ids and kind == "cds":
                print(f"[annotation] {path}:{n}: CDS without parent", file=sys.stderr)
            for tx in ids:
                if gid and not parents:
                    mapping[tx][unquote(gid)] = None
                    if len(mapping[tx]) > 1:
                        bad[tx] = "conflicting gene IDs"
                if kind == "exon" and not include_exons:
                    continue
                mapping.setdefault(tx, {})
                try:
                    segments[tx].append((sys.intern(chrom), strand, int(start), int(end), phase, kind))
                except ValueError:
                    bad[tx] = f"invalid coordinates at line {n}"
    for tx in segments:
        if tx not in mapping and tx in genes:
            mapping[tx][tx] = None
        mapping.setdefault(tx, {})
    for ids in mapping.values():
        genes.update(ids)
    for tx, items in segments.items():
        # Some GFFs attach CDS directly to gene features.
        if tx in genes and not mapping[tx]:
            mapping[tx][tx] = None
        if any(g in conflicts for g in mapping[tx]):
            bad[tx] = "conflicting gene coordinates or multisegment gene"
        if tx in transcripts and any(item[:2] != transcripts[tx] for item in items):
            bad[tx] = "inconsistent chromosome or strand"
    return list(genes), {k: tuple(v) for k, v in mapping.items()}, segments, bad


def ordered_blocks(items, kind, chrom, strand, size):
    blocks = sorted((x for x in items if x[5] == kind), key=lambda x: (x[2], x[3]))
    previous = 0
    for seqid, direction, start, end, _, _ in blocks:
        if (seqid, direction) != (chrom, strand) or not previous < start <= end <= size:
            raise ValueError("overlapping, inconsistent or out-of-range coordinates")
        previous = end
    return blocks[::-1] if strand == "-" else blocks


def phase_chain(blocks):
    phase = int(blocks[0][4]) if blocks[0][4] in ("0", "1", "2") else 0
    phases = []
    for _, _, start, end, _, _ in blocks:
        phases.append(phase)
        phase = (phase - (end - start + 1)) % 3
    return phases


def segment_dna(sequence, blocks, strand):
    parts = [sequence[start-1:end].upper() for _, _, start, end, _, _ in blocks]
    if any(not DNA.fullmatch(part) for part in parts):
        raise ValueError("invalid nucleotide")
    return [reverse_complement(part) for part in parts] if strand == "-" else parts


def metadata_path(path):
    return Path(str(path) + ".models.tsv")


def models(path):
    sidecar = metadata_path(path)
    if sidecar.exists():
        with sidecar.open() as handle:
            yield from csv.DictReader(handle, delimiter="\t")


def build_library(fasta, gtf, mode, filename):
    if __package__:
        from .build_junction_lib_v5 import calculate_entry, load_genome
    else:
        from build_junction_lib_v5 import calculate_entry, load_genome

    genes, mapping, segments, bad = annotation(gtf, mode == "exon")
    genome = load_genome(str(fasta))
    if mode not in ("CDS", "exon"):
        raise ValueError("Unknown CSQ library mode")
    if not segments:
        raise ValueError(f"No CDS or usable transcript features in {gtf}")
    with atomic_text(filename) as library, atomic_text(metadata_path(filename)) as info:
        writer = csv.writer(info, delimiter="\t", lineterminator="\n")
        writer.writerow(["Transcript", "GeneID", "Status", "Reason", "Chrom", "Strand",
                         "Coordinates", "First_phase", "Trailing_bases", "Protein", "Mode"])
        for tx in sorted(mapping):
            items = segments.get(tx, [])
            chrom, strand = items[0][:2] if items else ("", "")
            notes = []
            coords = aa = phase = tail = ""
            try:
                if any(c in tx for c in "\t\r\n"):
                    raise ValueError("control character in transcript ID")
                if tx in bad:
                    raise ValueError(bad[tx])
                if not items:
                    raise ValueError("no CDS")
                if strand not in ("+", "-") or chrom not in genome:
                    raise ValueError("unknown strand or chromosome")
                sequence = genome[chrom]
                coding = ordered_blocks(items, "cds", chrom, strand, len(sequence))
                if not coding:
                    raise ValueError("no CDS")
                phases = phase_chain(coding)
                phase = phases[0]
                if coding[0][4] not in ("0", "1", "2"):
                    notes.append("first_phase_fallback_zero")
                if any(str(p) != block[4] for p, block in zip(phases, coding)):
                    notes.append("phase_recalculated")
                fragments = segment_dna(sequence, coding, strand)
                cds = "".join(fragments)
                if len(cds) - phase < 3:
                    raise ValueError("no complete codon")
                tail = (len(cds) - phase) % 3
                coords = "|".join(f"{b[2]}-{b[3]}" for b in coding)
                blocks = coding
                if mode == "exon":
                    aa = translated(cds, phase)
                    blocks = ordered_blocks(items, "exon", chrom, strand, len(sequence)) or coding
                    phases = [next((p for c, p in zip(coding, phases)
                                    if block[2] <= c[2] and c[3] <= block[3]), ".") for block in blocks]
                    fragments = segment_dna(sequence, blocks, strand)
                status = "Single_CDS" if len(blocks) < 2 else "Eligible"
                if status == "Eligible":
                    entries = [calculate_entry((b[2], b[3], p), sequence, i == 0,
                                               i == len(blocks) - 1, strand)
                               for i, (b, p) in enumerate(zip(blocks, phases))]
                    library.write(f"{tx}\t{len(blocks)}\t{sum(map(len, fragments))}\t"
                                  f"{'|'.join(entries)}\t{'|'.join(fragments)}\n")
            except ValueError as exc:
                status = "Invalid_structure"
                notes.append(str(exc))
            for gene in mapping[tx] or ("",):
                writer.writerow([tx, gene, status if gene else "Unmapped_ID", ",".join(notes),
                                 chrom, strand, coords, phase, tail, aa, mode])
        declared = {g for ids in mapping.values() for g in ids}
        for gene in genes:
            if gene not in declared:
                writer.writerow(["", gene, "Invalid_structure", "no transcript", "", "", "", "", "", "", mode])
    return str(filename)
