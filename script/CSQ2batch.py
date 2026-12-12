#!/usr/bin/env python3
"""Batch CSQ comparison, conserved-gene NJ trees, and gene assessment."""

import argparse
import math
import os
import re
import sys
from contextlib import contextmanager
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))


from csq_assessment import classify_genes, summarize_gene_loci, audit_models, species_weights
from csq_inputs import models

@contextmanager
def working_directory(path):
    previous = Path.cwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(previous)


def safe_name(value):
    name = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value).strip())
    if not name or name in {".", ".."}:
        raise ValueError(f"Invalid species name: {value!r}")
    return name


def read_manifest(filename, dir_path="."):
    from CSQ2batchv2 import read_manifest as load
    return load(filename, dir_path)


def validate_target(fasta, gtf):
    fasta, gtf = Path(fasta).resolve(), Path(gtf).resolve()
    if not fasta.is_file():
        raise FileNotFoundError(f"Target FASTA not found: {fasta}")
    if not gtf.is_file():
        raise FileNotFoundError(f"Target GTF/GFF not found: {gtf}")
    return str(fasta), str(gtf)


def load_transcript_gene_map(filename):
    from csq_inputs import annotation
    return annotation(filename)[1]


def load_target_gene_ids(filename):
    from csq_inputs import annotation
    return annotation(filename)[0]


def run_pairwise(row, args, pair_dir):
    from CSQ2batchv2 import run_pairwise as run
    return run(row, args, pair_dir)


def load_pair_result(filename, species, version="legacy"):
    data = pd.read_csv(filename, sep="\t", keep_default_na=False,
                       dtype={"GeneA": str, "GeneB": str, "Algorithm_version": str},
                       usecols=lambda c: c in {"GeneA", "GeneB", "CSQ", "Algorithm_version"})
    if not {"GeneA", "GeneB", "CSQ"}.issubset(data):
        raise ValueError(f"{filename}: expected GeneA, GeneB and CSQ")
    if "Algorithm_version" in data:
        if not data.Algorithm_version.eq(version).all():
            raise ValueError(f"{filename}: expected version {version}")
    elif version != "legacy":
        raise ValueError(f"{filename}: unversioned scores require --algorithm-version legacy")
    data["CSQ"] = pd.to_numeric(data["CSQ"], errors="raise")
    if not data.CSQ.between(0, 1).all() or data[["GeneA", "GeneB"]].eq("").any().any():
        raise ValueError(f"{filename}: invalid CSQ or empty ID")
    if version == "legacy":
        data = data.sort_values("CSQ", ascending=False, kind="stable")
    best = data.drop_duplicates("GeneA").set_index("GeneA")
    return best.CSQ.rename(species), best.GeneB


def protein(sequence):
    try:
        from Bio.Seq import Seq
    except ImportError as exc:
        raise RuntimeError("Biopython is required for sequence translation and NJ trees") from exc
    sequence = sequence.upper().replace("U", "T")
    sequence = sequence[: len(sequence) - len(sequence) % 3]
    if not sequence:
        return ""
    return str(Seq(sequence).translate(to_stop=False)).rstrip("*").replace("*", "X")


def normalized_alignment_distance(seq_a, seq_b, aligner):
    if not seq_a or not seq_b:
        return 1.0
    score = aligner.score(seq_a, seq_b)
    self_score = max(aligner.score(seq_a, seq_a), aligner.score(seq_b, seq_b))
    return max(0.0, min(1.0, 1.0 - score / self_score)) if self_score else 1.0


def make_nj_tree(names, sequences):
    try:
        from Bio.Align import PairwiseAligner
        from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
    except ImportError as exc:
        raise RuntimeError("Biopython is required for NJ tree construction") from exc
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 1.0
    aligner.mismatch_score = 0.0
    aligner.open_gap_score = -0.5
    aligner.extend_gap_score = -0.1
    matrix = []
    for i, seq_a in enumerate(sequences):
        matrix.append([
            normalized_alignment_distance(seq_a, sequences[j], aligner)
            for j in range(i + 1)
        ])
    return DistanceTreeConstructor().nj(DistanceMatrix(names, matrix))


def select_conserved(summary, count, threshold, max_std):
    complete = summary.dropna(axis=1, how="any")
    if complete.empty:
        return []
    stats = pd.DataFrame({"minimum": complete.min(), "mean": complete.mean(), "std": complete.std(ddof=0)})
    selected = stats[(stats["minimum"] > threshold) & (stats["std"] <= max_std)]
    selected = selected.sort_values(["mean", "std"], ascending=[False, True])
    return selected.head(count).index.tolist()


def tree_distance(tree, first, second):
    try:
        return float(tree.distance(first, second))
    except (ValueError, AttributeError):
        return math.nan


def consensus_target_distances(trees, target_name, species_order):
    records = []
    for gene, tree in trees:
        records.append({"gene": gene, **{
            species: tree_distance(tree, target_name, species) for species in species_order
        }})
    distances = pd.DataFrame(records).set_index("gene") if records else pd.DataFrame(columns=species_order)
    consensus = distances.mean(axis=0, skipna=True).sort_values()
    return distances, consensus


def write_consensus_tree(trees, names, output_dir):
    """Average patristic distances across gene trees and write an NJ consensus."""
    try:
        from Bio import Phylo
        from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
    except ImportError as exc:
        raise RuntimeError("Biopython is required for consensus NJ tree construction") from exc
    full = pd.DataFrame(0.0, index=names, columns=names)
    for i, first in enumerate(names):
        for second in names[:i]:
            values = [tree_distance(tree, first, second) for _, tree in trees]
            values = [value for value in values if not math.isnan(value)]
            distance = sum(values) / len(values) if values else math.nan
            full.loc[first, second] = full.loc[second, first] = distance
    if full.isna().any().any():
        print("[warning] Consensus tree skipped because some species distances are unavailable", file=sys.stderr)
        return None
    lower = [[float(full.iloc[i, j]) for j in range(i + 1)] for i in range(len(names))]
    tree = DistanceTreeConstructor().nj(DistanceMatrix(names, lower))
    Phylo.write(tree, output_dir / "species_consensus.nwk", "newick")
    return tree


def consensus_tree_target_distances(tree, target_name, species_order):
    """Calculate target-to-species patristic distances on the consensus NJ tree."""
    if tree is None:
        return pd.Series(index=species_order, dtype=float, name="Consensus_NJ_distance")
    values = {
        species: tree_distance(tree, target_name, species)
        for species in species_order
    }
    return pd.Series(values, dtype=float, name="Consensus_NJ_distance").sort_values()

def relatedness_groups(summary, nwk_file, target_name):
    """Select topology-consistent Near and Far groups from an NJ tree.

    Near species are collected from successive small sister branches along
    the path leading away from the target. The largest child branch at each
    node is treated as the continuation of the backbone.

    Far species are selected as a complete clade containing one of the
    topologically deepest species relative to the target.

    Species in the middle are excluded from both groups.
    """
    from Bio import Phylo
    import copy
    import math

    tree = Phylo.read(str(nwk_file), "newick")

    tree_species = {
        terminal.name
        for terminal in tree.get_terminals()
        if terminal.name
    }

    if target_name not in tree_species:
        raise ValueError(
            f"Target species {target_name!r} was not found "
            f"in NJ tree: {nwk_file}"
        )

    valid_species = {
        str(species)
        for species in summary.index
        if str(species) in tree_species
        and str(species) != target_name
    }

    species_count = len(valid_species)

    if species_count == 0:
        return [], []

    if species_count == 1:
        return sorted(valid_species), []

    quarter_count = max(
        1,
        int(math.ceil(species_count * 0.25)),
    )

    # Work on a copy so the original tree is not changed.
    rooted_tree = copy.deepcopy(tree)

    target_terminal = next(
        terminal
        for terminal in rooted_tree.get_terminals()
        if terminal.name == target_name
    )

    rooted_tree.root_with_outgroup(target_terminal)

    # Find the target again because rerooting changes the tree structure.
    target_terminal = next(
        terminal
        for terminal in rooted_tree.get_terminals()
        if terminal.name == target_name
    )

    def valid_terminals(clade):
        """Return valid comparison species below a clade."""
        return [
            terminal.name
            for terminal in clade.get_terminals()
            if terminal.name in valid_species
        ]

    def mean_target_distance(species_names):
        """Mean patristic distance from the target."""
        if not species_names:
            return math.inf

        return sum(
            float(rooted_tree.distance(target_terminal, species))
            for species in species_names
        ) / len(species_names)

    # Build child-to-parent relationships after rerooting.
    parent_map = {}

    for parent in rooted_tree.find_clades(order="level"):
        for child in parent.clades:
            parent_map[child] = parent

    # ---------------------------------------------------------------
    # Near group
    # ---------------------------------------------------------------

    # Rerooting on the target creates:
    #
    # root
    # ├── target
    # └── all remaining species
    #
    # Therefore, begin inside the non-target remainder rather than treating
    # the complete remainder as the first Near branch.
    root_children = [
        child
        for child in rooted_tree.root.clades
        if target_name not in {
            terminal.name
            for terminal in child.get_terminals()
        }
    ]

    if not root_children:
        return [], []

    # There should normally be one remainder child after rerooting.
    backbone = max(
        root_children,
        key=lambda clade: len(valid_terminals(clade)),
    )

    near_species = []
    near_set = set()

    while backbone is not None:
        child_branches = [
            child
            for child in backbone.clades
            if valid_terminals(child)
        ]

        if not child_branches:
            break

        if len(child_branches) == 1:
            backbone = child_branches[0]
            continue

        # The largest child is treated as the continuing backbone. Smaller
        # children represent successive target-side sister branches.
        continuation = max(
            child_branches,
            key=lambda child: (
                len(valid_terminals(child)),
                mean_target_distance(valid_terminals(child)),
            ),
        )

        sister_branches = [
            child
            for child in child_branches
            if child is not continuation
        ]

        # For multifurcating nodes, process closer sister branches first.
        sister_branches.sort(
            key=lambda child: (
                mean_target_distance(valid_terminals(child)),
                len(valid_terminals(child)),
            )
        )

        added_at_this_level = False

        for sister in sister_branches:
            sister_species = [
                species
                for species in valid_terminals(sister)
                if species not in near_set
            ]

            if not sister_species:
                continue

            proposed_size = len(near_species) + len(sister_species)

            current_difference = (
                abs(len(near_species) - quarter_count)
                if near_species
                else math.inf
            )
            proposed_difference = abs(
                proposed_size - quarter_count
            )

            # Always accept the first genuine sister branch. Afterwards,
            # accept a complete branch only if it makes the group size
            # closer to the desired quarter.
            if (
                not near_species
                or proposed_difference <= current_difference
            ):
                near_species.extend(sister_species)
                near_set.update(sister_species)
                added_at_this_level = True
            else:
                break

            if len(near_species) >= quarter_count:
                break

        if len(near_species) >= quarter_count:
            break

        # Continue moving away from the target through the largest branch.
        backbone = continuation

        # Stop if adding the sister branches at this level would move the
        # group farther from the target size.
        if sister_branches and not added_at_this_level:
            break

    # ---------------------------------------------------------------
    # Far group
    # ---------------------------------------------------------------

    available_terminals = [
        terminal
        for terminal in rooted_tree.get_terminals()
        if terminal.name in valid_species
        and terminal.name not in near_set
    ]

    if not available_terminals:
        return near_species, []

    def topology_depth(terminal):
        """Number of tree edges from the target-rooted root."""
        return len(rooted_tree.get_path(terminal))

    # Find a terminal at the deepest topology level. Use patristic distance
    # only to resolve ties.
    farthest_terminal = max(
        available_terminals,
        key=lambda terminal: (
            topology_depth(terminal),
            float(
                rooted_tree.distance(
                    target_terminal,
                    terminal,
                )
            ),
        ),
    )

    far_candidates = []
    current_clade = farthest_terminal

    while True:
        candidate_species = valid_terminals(current_clade)
        candidate_set = set(candidate_species)

        if (
            candidate_species
            and candidate_set.isdisjoint(near_set)
        ):
            far_candidates.append({
                "species": candidate_species,
                "size_difference": abs(
                    len(candidate_species) - quarter_count
                ),
                "mean_distance": mean_target_distance(
                    candidate_species
                ),
            })

        if current_clade not in parent_map:
            break

        parent = parent_map[current_clade]
        parent_species = set(valid_terminals(parent))

        # Do not expand a Far clade into the Near group.
        if not parent_species.isdisjoint(near_set):
            break

        current_clade = parent

    if not far_candidates:
        return near_species, []

    far_candidate = min(
        far_candidates,
        key=lambda candidate: (
            candidate["size_difference"],
            -candidate["mean_distance"],
        ),
    )

    near_species = sorted(
        near_species,
        key=lambda species: float(
            rooted_tree.distance(target_terminal, species)
        ),
    )

    far_species = sorted(
        far_candidate["species"],
        key=lambda species: float(
            rooted_tree.distance(target_terminal, species)
        ),
        reverse=True,
    )

    return near_species, far_species
    
 

def calculate_assessment_thresholds(summary, consensus, weight_type,nwk_file,target_name):
    """Return the fixed grading policy and phylogenetic species groups."""
    overall_threshold = 0.90 if weight_type == "plant" else 0.95
    thresholds = {
        "overall_threshold": overall_threshold,
        "missing_fraction": 0.60,
        "high_species_score": 0.98,
        "high_species_count": 2,
    }
    near_species, far_species = (relatedness_groups(summary, nwk_file, target_name)
                                 if nwk_file is not None else ([], []))

    records = [
        {"threshold": "overall_threshold", "method": f"fixed_{weight_type}_policy",
         "final_value": overall_threshold},
        {"threshold": "missing_fraction", "method": "classification_policy",
         "final_value": 0.60},
        {"threshold": "high_species_score", "method": "classification_policy",
         "final_value": 0.98},
        {"threshold": "high_species_count", "method": "classification_policy",
         "final_value": 2},
    ]
    return thresholds, pd.DataFrame(records), near_species, far_species


def plot_locus_outputs(locus_assessment, assessments, threshold, output_dir):
    """Write Gene_label proportions, a pie chart, and a locus Q3 rank plot."""
    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise RuntimeError(
            "Plotting requires matplotlib; install the project requirements first"
        ) from exc

    output_dir = Path(output_dir)
    gene_labels = locus_assessment["label"]
    counts = gene_labels.value_counts().reindex(["Good", "Check", "NA"], fill_value=0)
    total = int(counts.sum())
    proportions = pd.DataFrame({
        "label": counts.index,
        "count": counts.values,
        "percentage": (counts.values / total * 100.0) if total else 0.0,
    })
    proportions.to_csv(
        output_dir / "gene_locus_proportions.tsv", sep="\t", index=False,
        float_format="%.4f",
    )

    if not total:
        (output_dir / "gene_locus_proportions.png").unlink(missing_ok=True)
    if total:
        fig, ax = plt.subplots(figsize=(7, 6))
        nonzero = counts[counts > 0]
        colors = {"Good": "#a4d8f4", "Check": "#f7c78c", "NA": "#BDBDBD"}
        ax.pie(
            nonzero.values,
            labels=[f"{label}\n(n={count})" for label, count in nonzero.items()],
            colors=[colors[label] for label in nonzero.index],
            autopct="%1.1f%%", startangle=90, counterclock=False,
            wedgeprops={"edgecolor": "white", "linewidth": 1.2},
        )
        ax.set_title(f"Gene_label classification (n={total})")
        ax.axis("equal")
        fig.tight_layout()
        fig.savefig(output_dir / "gene_locus_proportions.png", dpi=300, bbox_inches="tight")
        plt.close(fig)

    ranked = locus_assessment.copy()
    ranked["CSQ-Q3"] = pd.to_numeric(ranked["CSQ-Q3"], errors="coerce")
    ranked = ranked.dropna(subset=["CSQ-Q3"]).sort_values(
        "CSQ-Q3", ascending=False, kind="mergesort"
    ).reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(max(8.0, min(18.0, len(ranked) / 150.0)), 6))
    if len(ranked):
        ranks = ranked.index.to_numpy() + 1
        above = ranked["CSQ-Q3"].to_numpy() > threshold
        ax.scatter(ranks[~above], ranked.loc[~above, "CSQ-Q3"], s=9,
                   color="#9E9E9E", edgecolors="none", label="Below threshold")
        ax.scatter(ranks[above], ranked.loc[above, "CSQ-Q3"], s=11,
                   color="#D62728", edgecolors="none", label="Above threshold")
    ax.axhline(threshold, color="#D62728", linestyle="--", linewidth=1.4,
               label=f"Threshold = {threshold:.3f}")
    ax.set_xlabel("Gene rank (descending CSQ-Q3)")
    ax.set_ylabel("CSQ-Q3")
    ax.set_title("Gene-locus CSQ-Q3 rank")
    ax.grid(axis="y", linestyle=":", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(output_dir / "generank.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    print("Gene_label proportions:")
    for row in proportions.itertuples(index=False):
        print(f"  {row.label}: {row.count} ({row.percentage:.2f}%)")

def filter_suspected_same_species(summary, fraction_threshold=0.95, perfect_csq=0.999):
    """Remove species whose near-perfect CSQ covers almost all target genes."""
    if not 0 < fraction_threshold <= 1:
        raise ValueError("duplicate-species-perfect-fraction must be in (0, 1]")
    if not 0 <= perfect_csq <= 1:
        raise ValueError("duplicate-species-perfect-csq must be between 0 and 1")
    total_genes = len(summary.columns)

    records, excluded = [], []
    for species in summary.index:
        scores = pd.to_numeric(summary.loc[species], errors="coerce")
        valid_count = int(scores.notna().sum())
        perfect_count = int((scores >= perfect_csq).sum())
        # Use all target genes as denominator. Missing values are not perfect.
        perfect_fraction = perfect_count / max(total_genes, 1)
        is_excluded = perfect_fraction >= fraction_threshold
        if is_excluded:
            excluded.append(species)
        records.append({
            "Species": species,
            "Total_target_genes": total_genes,
            "Valid_CSQ_count": valid_count,
            "Valid_CSQ_fraction": valid_count / max(total_genes, 1),
            "Near_perfect_CSQ_count": perfect_count,
            "Near_perfect_CSQ_fraction": perfect_fraction,
            "Perfect_CSQ_cutoff": perfect_csq,
            "Exclusion_fraction_threshold": fraction_threshold,
            "Status": "Excluded_suspected_same_species" if is_excluded else "Retained",
        })
    return summary.drop(index=excluded), excluded, pd.DataFrame(records)


def exclude_manifest_species(manifest, requested_values):
    """Remove explicitly requested species before any pairwise calculation."""
    requested = []
    for value in requested_values or []:
        requested.extend(
            item.strip() for item in str(value).split(",") if item.strip()
        )
    # Preserve user order while removing duplicates.
    requested = list(dict.fromkeys(requested))
    if not requested:
        return manifest, []

    available = manifest["species"].astype(str).tolist()
    unknown = [species for species in requested if species not in available]
    if unknown:
        raise ValueError(
            "Requested exclusion species not found in manifest: "
            + ", ".join(unknown)
            + ". Available species: "
            + ", ".join(available)
        )
    filtered = manifest.loc[
        ~manifest["species"].isin(requested)
    ].reset_index(drop=True)
    if filtered.empty:
        raise ValueError("All manifest species were removed by --excusion-species")
    return filtered, requested


def parser():
    p = argparse.ArgumentParser(
        description="Run CSQ2sp against multiple species, build conserved-gene NJ trees, and assess genes.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("-f", "--target-fasta", required=True)
    p.add_argument("-g", "--target-gtf", required=True)
    p.add_argument("-w", "--weight-type", required=True, choices=["plant", "animal"])
    p.add_argument("-n", "--target-name", default="target")
    p.add_argument("-m", "--manifest", help="TSV columns: species, fasta, gtf, optional genepairs")
    p.add_argument("-o", "--output-dir", default="CSQ2spbatch_output")
    p.add_argument("-t", "--threads", type=int, default=8)
    p.add_argument("-d", "--type", choices=["CDS", "exon"], default="CDS")
    p.add_argument("--reuse", action="store_true", help="Reuse existing pairwise output.csq.tsv files")
    p.add_argument(
        "--excusion-species", "--exclude-species", action="append", default=[],
        metavar="SPECIES",
        help=(
            "Remove species from the manifest before CSQ2sp calculation. "
            "Repeat the option or provide comma-separated names."
        ),
    )
    p.add_argument(
        "--duplicate-species-perfect-fraction", type=float, default=0.95,
        help="Exclude a species when this fraction of all target genes has near-perfect CSQ.",
    )
    p.add_argument(
        "--duplicate-species-perfect-csq", type=float, default=0.999,
        help="CSQ treated as effectively equal to 1 for duplicate-species detection.",
    )
    return p

def run_batch(args, backend):
    args.target_fasta, args.target_gtf = validate_target(args.target_fasta, args.target_gtf)
    args.target_name = safe_name(args.target_name)
    if args.manifest:
        manifest = backend.read_manifest(args.manifest)
    else:
        dirpath = Path(__file__).parent.parent
        datasetpath=os.path.join(dirpath,"Genome_lib",args.weight_type)
        manifestfile=os.path.join(datasetpath,"species_manifest.tsv")
        manifest = backend.read_manifest(manifestfile,datasetpath)

    manifest, manually_excluded_species = exclude_manifest_species(
        manifest, args.excusion_species
    )
    if args.target_name in set(manifest["species"].map(safe_name)):
        raise ValueError("Target name must differ from every comparison species name")
    output_dir = Path(args.output_dir).resolve()
    pair_root = output_dir / "pairwise"
    pair_root.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({
        "Species": manually_excluded_species,
        "Reason": "Excluded_by_command_line",
    }).to_csv(
        output_dir / "manually_excluded_species.tsv", sep="\t", index=False
    )
    if manually_excluded_species:
        print(
            "[info] Species excluded before CSQ2sp calculation: "
            + ", ".join(manually_excluded_species)
        )
    # These detailed distance tables were produced by older versions.  The
    # consensus tree plus the concise near/far group table supersede them.
    for obsolete_name in ("species_relatedness.tsv", "species_distance_matrix.tsv"):
        obsolete_file = output_dir / obsolete_name
        if obsolete_file.is_file():
            obsolete_file.unlink()

    scores, mappings, pair_dirs = [], {}, {}
    for row in manifest.itertuples(index=False):
        pair_dir = pair_root / safe_name(row.species)
        pair_dirs[row.species] = pair_dir
        if args.pairwise_input:
            result = args.pairwise_input/safe_name(row.species)/"output.csq.tsv"
        else:
            result = backend.run_pairwise(row, args, pair_dir)
        score, mapping = load_pair_result(result, row.species, args.algorithm_version)
        scores.append(score)
        mappings[row.species] = mapping

    summary = pd.concat(scores, axis=1).T
    del scores
    summary.index.name = "Species"
    summary.columns.name = "Target_gene"
    summary, excluded_species, similarity_check = filter_suspected_same_species(
        summary,
        args.duplicate_species_perfect_fraction,
        args.duplicate_species_perfect_csq,
    )
    similarity_check.to_csv(
        output_dir / "species_similarity_check.tsv", sep="\t", index=False
    )
    if excluded_species:
        print(
            "[warning] Excluded suspected same-species comparisons: "
            + ", ".join(excluded_species),
            file=sys.stderr,
        )
        manifest = manifest.loc[
            ~manifest["species"].isin(excluded_species)
        ].reset_index(drop=True)
    if not len(summary.index):
        raise ValueError(
            "All comparison species were excluded as suspected same-species matches; "
            "inspect species_similarity_check.tsv or adjust the duplicate-species thresholds"
        )
    summary_tmp = summary.T
    summary_tmp.to_csv(output_dir / "CSQ_summary.tsv", sep="\t", na_rep="NA")
    
    conserved_count, conserved_threshold, conserved_max_std = 20, 0.95, 0.05
    genes = select_conserved(
        summary, conserved_count, conserved_threshold, conserved_max_std
    )
    pd.DataFrame({"Gene": genes}).to_csv(output_dir / "conserved_genes.tsv", sep="\t", index=False)
    if len(genes) < conserved_count:
        print(f"[warning] Only {len(genes)} genes satisfy the conserved-gene criteria", file=sys.stderr)

    trees = [] if args.pairwise_input else backend.build_trees(
        genes, manifest, mappings, pair_dirs, args.target_name, output_dir / "NJ_trees", args)
    (output_dir / "species_consensus.nwk").unlink(missing_ok=True)
    consensus_tree = None
    if trees:
        consensus_tree = write_consensus_tree(
            trees, [args.target_name] + manifest["species"].tolist(), output_dir
        )
    tree_distances, mean_gene_tree_distances = consensus_target_distances(
        trees, args.target_name, manifest["species"].tolist()
    )
    tree_distances.to_csv(output_dir / "NJ_target_distances.tsv", sep="\t", na_rep="NA")
    consensus = consensus_tree_target_distances(
        consensus_tree, args.target_name, manifest["species"].tolist()
    )
    nwk_file = output_dir / "species_consensus.nwk" if consensus_tree is not None else None
    if nwk_file is None:
        print("[info] No consensus tree. Phylogenetic labels are NA.", file=sys.stderr)
    thresholds, threshold_table, near_species, far_species = calculate_assessment_thresholds(
        summary,
        consensus,
        args.weight_type,
        nwk_file,
        args.target_name,
    )
    species_groups = pd.DataFrame(
        [(species, "Near") for species in near_species]
        + [(species, "Far") for species in far_species],
        columns=["Species", "Relatedness_group"],
    )
    species_groups.to_csv(
        output_dir / "species_groups.tsv", sep="\t", index=False
    )
    threshold_table["near_species"] = ",".join(near_species)
    threshold_table["far_species"] = ",".join(far_species)
    threshold_table.to_csv(
        output_dir / "assessment_thresholds.tsv", sep="\t", index=False, na_rep="NA"
    )
    pd.DataFrame({"Species": summary.index, "Weight": species_weights(summary.index, args.species_tree),
                  "Source": "tree" if args.species_tree else "genus"}).to_csv(
                      output_dir/"species_weights.tsv", sep="\t", index=False)
    if not args.pairwise_input and args.algorithm_version != "legacy":
        library = backend.ensure_target_library(args, output_dir)
        transcript_gene_map, declared = {}, {}
        for row in models(library):
            if row["GeneID"]:
                declared[row["GeneID"]] = None
                if row["Transcript"]:
                    transcript_gene_map.setdefault(row["Transcript"], []).append(row["GeneID"])
        all_gene_ids = list(declared)
    else:
        from csq_inputs import annotation
        all_gene_ids, transcript_gene_map, segments, bad = annotation(args.target_gtf)
        del segments, bad
        unknown = set(summary.columns).difference(transcript_gene_map)
        if args.pairwise_input and unknown:
            raise ValueError(f"Pairwise input has {len(unknown)} transcripts absent from target annotation")
    assessments = classify_genes(
        summary,
        consensus,
        args,
        thresholds=thresholds,
        near_species=near_species,
        far_species=far_species,
        transcript_gene_map=transcript_gene_map,
    )
    missing_gene_ids = int(assessments["GeneID"].eq("NA").sum())
    if missing_gene_ids:
        print(
            f"[warning] No GeneID mapping found for {missing_gene_ids} target transcripts",
            file=sys.stderr,
        )
    assessments.to_csv(output_dir / "gene_assessment.tsv", sep="\t", index=False, na_rep="NA")
    locus_assessment = summarize_gene_loci(assessments, all_gene_ids or None)
    if not args.pairwise_input and args.algorithm_version != "legacy":
        audit_models(models(library), assessments, locus_assessment, output_dir, args.algorithm_version)
    else:
        for name in ("coverage.tsv", "transcript_status.tsv"):
            (output_dir/name).unlink(missing_ok=True)
        locus_assessment["Algorithm_version"] = args.algorithm_version

    locus_assessment.to_csv(
        output_dir / "gene_locus_classify.tsv",
        sep="\t",
        index=False,
        na_rep="",
    )
    sites = output_dir/"intron_evidence.tsv"
    if args.algorithm_version == "2.0" and not args.pairwise_input:
        from csq_sites import summarize_sites
        summarize_sites(((s, pair_dirs[s]/"output.sites.tsv") for s in manifest.species), sites)
    else:
        sites.unlink(missing_ok=True)
    plot_locus_outputs(
        locus_assessment,
        assessments,
        thresholds["overall_threshold"],
        output_dir,
    )
    print(f"Done. Results: {output_dir}")

    return 0


def main(args_list=None):
    import CSQ2batchv2
    return CSQ2batchv2.main(args_list)


if __name__ == "__main__":
    raise SystemExit(main())
