#!/usr/bin/env python3
"""Library construction and pairwise backend for csq2batch."""
import fcntl
import json
import sys
from contextlib import contextmanager
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import CSQ2batch as legacy
from csq_inputs import (CACHE_VERSION, DEFAULT_VERSION, add_version, annotation, atomic_text,
                        fingerprint, metadata_path, models, protein)
from csq_homology import DIAMOND, add_homology, match, read_table, settings
from csq_pairs import csq_calculation2db
from loaddata import load_junction_data, records


def load_transcript_gene_map(filename):
    return annotation(filename)[1]


def load_target_gene_ids(filename):
    return annotation(filename)[0]


def _resolve_input(value, base_dir):
    if not value:
        return ""
    path = Path(value)
    if not path.is_absolute():
        path = base_dir / path
    return str(path.resolve())


def read_manifest(filename, dir_path="."):
    """Read either species+lib or species+fasta+gtf manifest layouts."""
    base_hint = Path(dir_path).resolve()
    candidate = base_hint / filename
    manifest_path = candidate if candidate.is_file() else Path(filename).resolve()
    table = pd.read_csv(manifest_path, sep="\t", dtype=str, keep_default_na=False)
    if "species" not in table.columns:
        raise ValueError("Manifest must contain a species column")
    if table.empty:
        raise ValueError("Manifest contains no comparison species")
    if table["species"].duplicated().any():
        duplicates = table.loc[table["species"].duplicated(), "species"].tolist()
        raise ValueError(f"Duplicate species names: {duplicates}")

    for column in ("lib", "fasta", "gtf", "genepairs"):
        if column not in table.columns:
            table[column] = ""
    base_dir = manifest_path.parent
    for column in ("lib", "fasta", "gtf", "genepairs"):
        table[column] = table[column].map(lambda value: _resolve_input(value, base_dir))

    for row in table.itertuples(index=False):
        if row.lib:
            if not Path(row.lib).is_file():
                raise FileNotFoundError(f"{row.species}: lib file not found: {row.lib}")
        elif row.fasta and row.gtf:
            for label, value in (("fasta", row.fasta), ("gtf", row.gtf)):
                if not Path(value).is_file():
                    raise FileNotFoundError(f"{row.species}: {label} file not found: {value}")
        else:
            raise ValueError(
                f"{row.species}: provide either lib, or both fasta and gtf"
            )
        if row.genepairs and not Path(row.genepairs).is_file():
            raise FileNotFoundError(
                f"{row.species}: genepairs file not found: {row.genepairs}"
            )
    slugs = table.species.map(legacy.safe_name)
    if slugs.duplicated().any() or "target" in set(slugs):
        raise ValueError("Species names collide after filename normalization or use reserved 'target'")
    return table


@contextmanager
def locked(path):
    with Path(str(path)+".lock").open("a") as stream:
        fcntl.flock(stream, fcntl.LOCK_EX)
        yield


def digest(path, args):
    """Memoize only within an invocation, invalidating on file replacement or modification."""
    path = Path(path).resolve()
    stat = path.stat()
    key = (str(path), stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)
    cache = vars(args).setdefault("_digests", {})
    if key not in cache:
        cache[key] = fingerprint(path)
    return cache[key]


def is_current(meta, inputs, outputs):
    if not meta.is_file() or not all(p.is_file() for p in outputs):
        return False
    try:
        saved = json.loads(meta.read_text())
    except (ValueError, OSError):
        return False
    return (isinstance(saved, dict) and saved.get("inputs") == inputs
            and saved.get("outputs") == [fingerprint(p) for p in outputs])


def publish(meta, inputs, outputs):
    with atomic_text(meta) as handle:
        json.dump({"inputs": inputs, "outputs": [fingerprint(p) for p in outputs]},
                  handle, sort_keys=True)


def _build_library(fasta, gtf, output_stem, args):
    from csq_oneStep import build_junciton_lib
    output_stem = Path(output_stem).resolve()
    output_stem.parent.mkdir(parents=True, exist_ok=True)
    library = Path(str(output_stem)+"_lib.tsv")
    meta = Path(str(library)+".meta")
    version = getattr(args, "algorithm_version", DEFAULT_VERSION)
    outputs = [library] if version == "legacy" else [library, metadata_path(library)]
    inputs = [CACHE_VERSION, version, getattr(args, "type", "CDS"), digest(fasta, args), digest(gtf, args)]
    key = (library, *inputs)
    built = vars(args).setdefault("_built", {})
    if (key in built and all(p.is_file() for p in outputs)
            and built[key] == [digest(p, args) for p in outputs]):
        return library
    with locked(meta):
        if getattr(args, "rebuild_libs", False) or not is_current(meta, inputs, outputs):
            meta.unlink(missing_ok=True)
            args.debug = getattr(args, "debug", False)
            build_junciton_lib(str(fasta), str(gtf), inputs[2], str(output_stem), args)
            publish(meta, inputs, outputs)
        built[key] = [digest(p, args) for p in outputs]
    return library


def ensure_target_library(args, batch_root):
    return _build_library(args.target_fasta, args.target_gtf, batch_root/"libraries"/"target", args)


def ensure_reference_library(row, args, batch_root):
    if row.lib:
        return Path(row.lib).resolve()
    stem = batch_root/"libraries"/legacy.safe_name(row.species)
    return _build_library(row.fasta, row.gtf, stem, args)


def library_signature(path, args):
    return [digest(path, args), digest(metadata_path(path), args) if metadata_path(path).exists() else None]


def run_pairwise(row, args, pair_dir):
    pair_dir = Path(pair_dir).resolve()
    pair_dir.mkdir(parents=True, exist_ok=True)
    root = pair_dir.parent.parent
    args.algorithm_version = getattr(args, "algorithm_version", DEFAULT_VERSION)
    version = args.algorithm_version
    target = ensure_target_library(args, root)
    reference = ensure_reference_library(row, args, root)
    query_key = library_signature(target, args)
    mode, k = settings(args, "forward")
    prefix = pair_dir/"output"
    outputs = [pair_dir/"output.csq.tsv", pair_dir/"output.unscored.tsv"]
    evidence = pair_dir/"output.homology.tsv"
    if not row.genepairs:
        outputs.append(evidence)
    if version == "2.0":
        outputs.append(pair_dir/"output.sites.tsv")
    inputs = {"cache": CACHE_VERSION, "version": version, "target": query_key,
              "target_inputs": [digest(args.target_fasta, args), digest(args.target_gtf, args)],
              "reference_inputs": [] if row.lib else [digest(row.fasta, args), digest(row.gtf, args)],
              "reference": library_signature(reference, args), "species": row.species,
              "mode": args.type, "weight": args.weight_type,
              "pairing": ["manual", digest(row.genepairs, args)] if row.genepairs else
                         [mode, k, "1e-5", digest(DIAMOND, args), int(args.threads)]}
    meta = pair_dir/"output.csq.meta"
    with locked(meta):
        if getattr(args, "reuse", False) and is_current(meta, inputs, outputs):
            return outputs[0]
        meta.unlink(missing_ok=True)
        if getattr(args, "_query_key", None) != (query_key, version):
            args._query = load_junction_data(target, version == "legacy")
            args._query_key = (query_key, version)
        other = load_junction_data(reference, version == "legacy")
        print(f"[CSQ] {args.target_name} vs {row.species}", flush=True)
        if row.genepairs:
            pairs = read_table(row.genepairs)
            evidence.unlink(missing_ok=True)
        else:
            pairs = match(args._query, other, args, prefix, "forward")
        csq_calculation2db(args._query, other, pairs, prefix, args.weight_type, version)
        publish(meta, inputs, outputs)
    return outputs[0]


def _proteins(path, wanted, version):
    result = {}
    for _, name, record in records(path, legacy=version == "legacy"):
        if name in wanted:
            result[name] = (legacy.protein("".join(record["seq"])) if version == "legacy"
                            else protein(record))
    if version != "legacy":
        for row in models(path):
            if row["Mode"] == "exon" and row["Transcript"] in wanted:
                result[row["Transcript"]] = row["Protein"]
    return result


def build_trees(genes, manifest, mappings, pair_dirs, target_name, tree_dir, args):
    if not genes:
        return []
    from Bio import Phylo
    root = Path(args.output_dir).resolve()
    version = args.algorithm_version
    target = _proteins(ensure_target_library(args, root), set(genes), version)
    refs = {}
    for row in manifest.itertuples(index=False):
        wanted = {mappings[row.species].get(g) for g in genes}
        refs[row.species] = _proteins(ensure_reference_library(row, args, root), wanted, version)
    tree_dir.mkdir(parents=True, exist_ok=True)
    trees = []
    for gene in genes:
        sequences = [target.get(gene)]
        for s in manifest.species:
            sequences.append(refs[s].get(mappings[s].get(gene)))
        if all(sequences):
            tree = legacy.make_nj_tree([target_name, *manifest.species], sequences)
            Phylo.write(tree, tree_dir/f"{legacy.safe_name(gene)}.nwk", "newick")
            trees.append((gene, tree))
    return trees


def parser():
    result = legacy.parser()
    for action in result._actions:
        if action.dest == "manifest":
            action.help = "TSV with species+lib or species+fasta+gtf, optional genepairs"
    result.add_argument("--debug", action="store_true")
    result.add_argument("--rebuild-libs", action="store_true")
    result.add_argument("--species-tree", help="Independent Newick species tree for rule D")
    result.add_argument("--pairwise-input", type=Path,
                        help="Read existing <species>/output.csq.tsv files for grading only")
    add_version(result)
    add_homology(result)
    return result


def main(args_list=None):
    args = parser().parse_args(args_list)
    root = Path(args.output_dir).resolve()
    root.mkdir(parents=True, exist_ok=True)
    if args.pairwise_input and (args.reuse or args.rebuild_libs):
        raise ValueError("--pairwise-input is read-only grading, incompatible with cache options")
    with locked(root/"batch"):
        from types import SimpleNamespace
        backend = SimpleNamespace(read_manifest=read_manifest, run_pairwise=run_pairwise,
                                  build_trees=build_trees, ensure_target_library=ensure_target_library)
        return legacy.run_batch(args, backend)


if __name__ == "__main__":
    raise SystemExit(main())
