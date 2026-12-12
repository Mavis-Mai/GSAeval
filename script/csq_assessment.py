"""Transcript and locus assessment with independent species-weight sensitivity tests."""
import math
import re
import warnings
from collections import Counter

import numpy as np
import pandas as pd


def genus(name):
    return re.split(r"[\s_]+", str(name).strip())[0].casefold()


def species_weights(names, tree_path=None):
    """Fair-proportion weights for sampled tips or equal weight per genus."""
    counts = Counter(map(genus, names))
    if not tree_path:
        return np.array([1/counts[genus(s)] for s in names])
    from Bio import Phylo
    tree = Phylo.read(tree_path, "newick")
    tips = [tip.name for tip in tree.get_terminals()]
    lookup = {str(n).replace(" ", "_"): i for i, n in enumerate(names)}
    normalized = [str(n).replace(" ", "_") for n in tips]
    if len(set(normalized)) != len(tips) or set(lookup) - set(normalized):
        raise ValueError("Independent tree requires unique tips and all retained references")
    weights = np.zeros(len(names))
    for branch in tree.find_clades():
        if branch is tree.root:
            continue
        indices = [lookup[key] for tip in branch.get_terminals()
                   if (key := str(tip.name).replace(" ", "_")) in lookup]
        if not indices:
            continue
        length = branch.branch_length
        if length is None or not math.isfinite(length) or length < 0:
            raise ValueError("Species tree needs finite nonnegative branch lengths")
        weights[indices] += length / len(indices)
    if np.any(weights <= 0):
        raise ValueError("Every retained species needs positive tree weight")
    return weights


def weighted_stats(scores, weights):
    """Linearly interpolate weighted ranks, reducing to pandas Q3 for equal weights."""
    order = np.argsort(scores, axis=0, kind="stable")
    sorted_scores = np.take_along_axis(scores, order, axis=0)
    w = np.where(np.isnan(sorted_scores), 0., weights[order])
    totals = w.sum(axis=0)
    effective_n = np.divide(totals**2, (w*w).sum(axis=0),
                            out=np.zeros_like(totals), where=totals > 0)
    centers = w.cumsum(axis=0) - .5*w
    q3 = np.full(len(totals), np.nan)
    for i, n in enumerate((w > 0).sum(axis=0)):
        if n:
            pos = centers[:n, i]
            q3[i] = np.interp(.25*pos[0] + .75*pos[-1], pos, sorted_scores[:n, i])
    return q3, np.round(1-totals/weights.sum(), 12), effective_n


def classify_genes(summary, consensus, args, thresholds=None, near_species=None,
                   far_species=None, transcript_gene_map=None):
    if thresholds is None or near_species is None or far_species is None:
        raise ValueError("Specify thresholds and species groups (empty groups are allowed)")
    data = summary.to_numpy(dtype=float)
    high = data >= thresholds["high_species_score"]
    genera = np.array([genus(s) for s in summary.index])
    genera_count = np.zeros(data.shape[1], dtype=int)
    for g in set(genera):
        genera_count += high[genera == g].any(axis=0)
    count = np.isfinite(data).sum(axis=0)
    missing = np.isnan(data).mean(axis=0)
    weights = species_weights(summary.index, getattr(args, "species_tree", None))
    wq, wm, n_eff = weighted_stats(data, weights)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        q1, q2, q3 = (np.nanquantile(data, [.25, .5, .75], axis=0)
                      if data.shape[1] else (np.array([]),)*3)
        near = np.nanmean(data[summary.index.isin(near_species)], axis=0)
        far = np.nanmean(data[summary.index.isin(far_species)], axis=0)
    phylo = np.where(np.isnan(near) | np.isnan(far), "NA",
                     np.where(near >= far, "consistent", "discordance"))

    def grade(fraction, quartile):
        return np.where(fraction >= thresholds["missing_fraction"], "NA",
                        np.where(quartile > thresholds["overall_threshold"], "Good", "Check"))

    b = grade(missing, q3)
    a = np.where(high.sum(axis=0) >= thresholds["high_species_count"], "Good", b)
    c = np.where(genera_count >= thresholds["high_species_count"], "Good", b)
    d = grade(wm, wq)
    mapping = transcript_gene_map or {}
    result = pd.DataFrame({
        "Transcript": summary.columns, "GeneID": [mapping.get(k) or "NA" for k in summary.columns],
        "CSQ-Q1": q1, "CSQ-Q2": q2, "CSQ-Q3": q3, "Gene_label": a,
        "Gene_phylogenetic_label": phylo, "Scored_species": count, "Missing_fraction": missing,
        "High_species": high.sum(axis=0), "High_genera": genera_count,
        "Rule_A": a, "Rule_B": b, "Rule_C": c, "Rule_D": d,
        "Weighted_Q3": wq, "Weighted_missing": wm, "Effective_species": n_eff,
        "Algorithm_version": getattr(args, "algorithm_version", "legacy"),
    })
    return result.explode("GeneID", ignore_index=True)


def locus_labels(table, column="Gene_label"):
    """Good takes priority, Check requires unanimous Check among assessed transcripts."""
    labels = table[column].fillna("NA").astype(str).str.strip()
    flags = pd.DataFrame({"Good": labels.eq("Good"), "Check": labels.eq("Check")})
    grouped = flags.groupby(table["GeneID"], sort=False)
    good, check = grouped.Good.any(), grouped.Check.all()
    return pd.Series(np.where(good, "Good", np.where(check, "Check", "NA")),
                     index=good.index, name="label")


def summarize_gene_loci(assessments, all_gene_ids=None):
    data = assessments.copy()
    data["GeneID"] = data.GeneID.fillna("NA").astype(str).str.strip().replace("", "NA")
    unmapped = data.GeneID.eq("NA")
    if "Transcript" in data:
        data.loc[unmapped, "GeneID"] = "unmapped:" + data.loc[unmapped, "Transcript"].astype(str)
    result = locus_labels(data).to_frame()
    matches = data.Gene_label.fillna("NA").eq(data.GeneID.map(result.label))
    q3 = pd.to_numeric(data["CSQ-Q3"], errors="coerce").where(matches)
    result["CSQ-Q3"] = q3.groupby(data.GeneID).max()
    for col in ("Rule_A", "Rule_B", "Rule_C", "Rule_D"):
        if col in data:
            result[col] = locus_labels(data, col)
    if all_gene_ids is not None:
        result = result.reindex(pd.Index(list(dict.fromkeys(all_gene_ids)), name="GeneID"))
        result["label"] = result.label.fillna("Missing homologous genes")
    return result.reset_index()


def audit_models(models, assessments, loci, output_dir, version):
    """Keep structural exclusions separate from evidence and grade labels."""
    evidence = assessments.drop_duplicates("Transcript").set_index("Transcript").Gene_label
    table = pd.DataFrame(models, columns=["Transcript", "GeneID", "Status", "Reason"])
    scored = table.Transcript.isin(evidence.index)
    eligible = table.Status.eq("Eligible")
    table.loc[eligible & ~scored, "Status"] = "No_hit"
    table.loc[eligible & scored, "Status"] = "Scored"
    table.loc[eligible & table.Transcript.map(evidence).eq("NA"), "Status"] = "Insufficient_evidence"
    table["Algorithm_version"] = version
    table.to_csv(output_dir/"transcript_status.tsv", sep="\t", index=False)
    order = ["Invalid_structure", "Single_CDS", "No_hit", "Insufficient_evidence", "Scored"]
    rank = table.Status.map(dict(zip(order, range(len(order)))))
    best = rank.groupby(table.GeneID).max()
    loci["Status"] = loci.GeneID.map(best).map(dict(enumerate(order))).fillna("Unmapped_ID")
    evaluated = loci.label.isin(["Good", "Check", "NA"])
    mapped = evaluated & ~loci.Status.eq("Unmapped_ID")
    loci.loc[mapped, "Status"] = np.where(loci.loc[mapped, "label"].eq("NA"),
                                         "Insufficient_evidence", "Scored")
    loci["Algorithm_version"] = version
    total = len(loci)
    eligible = int(loci.Status.isin(order[2:]).sum())
    observed = int(mapped.sum())
    rows = []
    for status in order+["Unmapped_ID"]:
        number = int(loci.Status.eq(status).sum())
        rows.append((status, number, table.loc[table.Status == status, "Transcript"].replace("", np.nan).nunique(),
                     total, eligible, observed, version))
    pd.DataFrame(rows, columns=["Status", "Loci", "Transcripts", "Total_loci", "Eligible_loci", "With_CSQ",
                                "Algorithm_version"]).to_csv(output_dir/"coverage.tsv", sep="\t", index=False)
