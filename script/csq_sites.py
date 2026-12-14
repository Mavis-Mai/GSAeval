"""Independent, protein-aligned intron diagnostics for experimental CSQ 2.0."""
import csv
from collections import defaultdict

from Bio.Align import PairwiseAligner
if __package__:
    from .csq_inputs import atomic_text, protein
else:
    from csq_inputs import atomic_text, protein

METRICS = ["Intron_position_score", "Callable_fraction", "Worst_local_score",
           "Abnormal_sites", "Abnormal_fraction"]
SITE_COLUMNS = ["A_CDS", "B_CDS", "A_location", "B_location", "A_offset", "B_offset",
                "A_codon_phase", "B_codon_phase", "Event", "Shift_nt", "Local_score"]
FLANK = 3
MAX_SHIFT = 30


def boundaries(record):
    chrom, strand, coords = record.get("location", ("", "", ""))
    coords = coords.split("|") if coords else []
    if "coding_phase" in record:
        sizes = [int(c.split("-")[1])-int(c.split("-")[0])+1 for c in coords]
    else:
        sizes = [x[1] for x in record["cds"]]
    offset = -record.get("coding_phase", record["cds"][0][0])
    sites = []
    for i, size in enumerate(sizes[:-1], 1):
        offset += size
        loc = f"{chrom}:{coords[i-1]}|{coords[i]}:{strand}" if coords else ""
        sites.append((i, loc, offset, offset % 3))
    return sites


def project(left, right):
    """Project only ungapped windows with informative residues on both sides."""
    if not left or not right or len(left)*len(right) > 25_000_000:
        return {}, {}
    if left == right:
        blocks = [((0, len(left)), (0, len(right)))]
    else:
        aligner = PairwiseAligner()
        aligner.mode = "global"
        aligner.match_score, aligner.mismatch_score = 2, -1
        aligner.open_gap_score, aligner.extend_gap_score = -8, -1
        # Fix tie direction before aligning, including for reversed calls.
        a, b = sorted((left, right))
        x, y = aligner.align(a, b)[0].aligned
        blocks = zip(x, y) if left == a else zip(y, x)
    forward, reverse = {}, {}
    for (i, end), (j, _) in blocks:
        for k in range(FLANK, end-i-FLANK+1):
            x, y = int(i+k), int(j+k)
            l, r = left[x-FLANK:x+FLANK], right[y-FLANK:y+FLANK]
            if "X" in l+r or sum(a == b for a, b in zip(l, r)) < FLANK:
                continue
            forward[x], reverse[y] = y, x
    return forward, reverse


def site_scores(a, b, sites=None):
    left, right = boundaries(a), boundaries(b)
    fwd, rev = project(protein(a), protein(b))
    total = len(left)+len(right)
    callable_count = exact = 0
    events = []

    def mapped(site, positions):
        codon, phase = divmod(site[2], 3)
        if codon in positions:
            return 3*positions[codon]+phase

    valid_a = {s: mapped(s, fwd) for s in left}
    valid_b = {s: mapped(s, rev) for s in right}
    # Exact matches always win. Resolve remaining local shifts one-to-one.
    candidates = []
    for x, projected in valid_a.items():
        if projected is None:
            continue
        for y, back in valid_b.items():
            if back is None:
                continue
            delta = y[2] - projected
            if abs(delta) <= MAX_SHIFT and back-x[2] == delta:
                candidates.append((abs(delta), min(x[2], y[2]), max(x[2], y[2]), x, y, delta))
    for _, _, _, x, y, shift in sorted(candidates):
        if x not in valid_a or y not in valid_b:
            continue
        del valid_a[x], valid_b[y]
        events.append((x, y, "Shifted" if shift else "Conserved", shift))
    for x, projected in valid_a.items():
        events.append((x, None, "Target_only" if projected is not None else "Uncallable", None))
    for y, projected in valid_b.items():
        events.append((None, y, "Reference_only" if projected is not None else "Uncallable", None))
    scores = []
    for x, y, event, shift in events:
        local = None
        if event != "Uncallable":
            local = int(event == "Conserved")
            scores.append(local)
            callable_count += int(bool(x))+int(bool(y))
            exact += 2*local
        if sites is not None:
            fields = {}
            for key, site in (("A", x), ("B", y)):
                for tag, value in zip(("CDS", "location", "offset", "codon_phase"), site or ("",)*4):
                    fields[f"{key}_{tag}"] = value
            sites.append(dict(fields, Event=event, Shift_nt=shift, Local_score=local))
    return dict(zip(METRICS, [
        round(exact/callable_count, 6) if callable_count else None,
        round(callable_count/total, 6) if total else None,
        min(scores) if scores else None, scores.count(0),
        round(scores.count(0)/len(scores), 6) if scores else None]))


def summarize_sites(species_paths, destination):
    """Count each reference species at most once per target boundary."""
    # Bitsets bound the memory footprint to three integers per boundary.
    counts = defaultdict(lambda: [0, 0, 0])
    names = []
    for species, path in species_paths:
        bit = 1 << len(names)
        names.append(species)
        with open(path) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if not row["A_CDS"]:
                    continue
                key = (row["GeneA"], row["A_CDS"], row["A_location"])
                event = row["Event"]
                index = 0 if event == "Conserved" else 2 if event == "Uncallable" else 1
                counts[key][index] |= bit
    def species_list(mask):
        return "|".join(sorted(s for i,s in enumerate(names) if mask & (1 << i)))

    with atomic_text(destination) as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["Transcript", "CDS", "Location", "Support", "Conflict",
                         "Uncallable", "Support_species", "Conflict_species"])
        for key, (support, conflict, unknown) in sorted(counts.items()):
            ambiguous = support & conflict
            support, conflict = support & ~ambiguous, conflict & ~ambiguous
            unknown = (unknown | ambiguous) & ~(support | conflict)
            writer.writerow([*key, support.bit_count(), conflict.bit_count(), unknown.bit_count(),
                             species_list(support), species_list(conflict)])
