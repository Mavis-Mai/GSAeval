"""Select protein homologs before structural scoring."""
import subprocess
import tempfile
from pathlib import Path
from urllib.parse import quote, unquote

import pandas as pd
from Bio.Seq import Seq

if __package__:
    from .csq_inputs import atomic_text, protein
else:
    from csq_inputs import atomic_text, protein

DIAMOND = Path(__file__).resolve().with_name("diamond")
HIT_COLUMNS = ["Gene_Q", "Gene_R", "Bitscore_Q2R", "Evalue", "Identity",
               "Query_coverage", "Reference_coverage"]


def add_homology(parser):
    parser.add_argument("--homology", choices=["forward", "reciprocal", "candidates"],
                        help="Protein-only selection. 2.0 defaults to candidates")
    parser.add_argument("-k", "--max-target-seqs", type=int,
                        help="DIAMOND hit cap (default 2, candidates 5)")


def settings(args, default):
    mode = getattr(args, "homology", None)
    if mode is None:
        mode = "candidates" if getattr(args, "algorithm_version", "") == "2.0" else default
    k = getattr(args, "max_target_seqs", None)
    if k is None:
        k = 5 if mode == "candidates" else 2
    if k < 1 or int(args.threads) < 1:
        raise ValueError("DIAMOND threads and hit cap must be positive")
    return mode, k


def getProt(libdata, output, isbusco=True, legacy=False):
    path = str(output)+".fa"
    entries = ((f"{family}-{name}", record) for family, group in libdata.items()
               for name, record in group.items()) if isbusco else libdata.items()
    with atomic_text(path) as handle:
        for name, record in entries:
            aa = str(Seq("".join(record["seq"])).translate()) if legacy else protein(record)
            if aa:
                handle.write(f">{quote(name, safe='')}\n{aa}\n")
    return path


def hits(query, reference, threads, k, legacy=False):
    if int(k) < 1 or int(threads) < 1:
        raise ValueError("DIAMOND threads and hit cap must be positive")
    if not Path(query).stat().st_size or not Path(reference).stat().st_size:
        return pd.DataFrame(columns=HIT_COLUMNS)
    with tempfile.TemporaryDirectory(prefix="csq_diamond_") as tmp:
        db, out = Path(tmp)/"db.dmnd", Path(tmp)/"hits.tsv"
        subprocess.run([str(DIAMOND), "makedb", "--in", str(reference), "--db", str(db),
                        "--threads", str(threads), "--quiet"], check=True)
        subprocess.run([str(DIAMOND), "blastp", "--query", str(query), "--db", str(db),
                        "--threads", str(threads), "--outfmt", "6", "qseqid", "sseqid",
                        "bitscore", "evalue", "pident", "qcovhsp", "scovhsp",
                        "-k", str(k), "--evalue", "1e-5", "--out", str(out), "--quiet"],
                       check=True)
        table = pd.read_csv(out, sep="\t", names=HIT_COLUMNS, keep_default_na=False,
                            dtype={"Gene_Q": str, "Gene_R": str})
    for key in HIT_COLUMNS[:2]:
        table[key] = table[key].map(unquote)
    if legacy:
        return table.sort_values("Bitscore_Q2R", ascending=False, kind="stable")
    return table.sort_values(["Gene_Q", "Bitscore_Q2R", "Query_coverage",
                              "Reference_coverage", "Evalue", "Gene_R"],
                             ascending=[True, False, False, False, True, True])


def choose(forward, reverse, reference, mode):
    """Rank hits and annotate ties and reciprocal support, independent of CSQ."""
    table = forward.copy()
    genes = {key: tuple(sorted(r["genes"])) for key, r in reference.items() if r.get("genes")}
    table["Reference_unit"] = ["gene" if name in genes else "transcript" for name in table.Gene_R]
    table["Reference_gene"] = ["|".join(genes.get(name, (name,))) for name in table.Gene_R]
    table["Isoform_duplicate"] = table.duplicated(["Gene_Q", "Reference_unit", "Reference_gene"])
    first = ~table.duplicated("Gene_Q")
    if reverse is None:
        table["Bitscore_R2Q"] = pd.NA
        table["Reciprocal"] = pd.NA
        rbh = pd.Series(False, index=table.index)
    else:
        best = reverse.drop_duplicates("Gene_Q").set_index("Gene_Q")
        reciprocal = table.Gene_R.map(best.Gene_R).eq(table.Gene_Q)
        table["Bitscore_R2Q"] = table.Gene_R.map(best.Bitscore_Q2R).where(reciprocal)
        rbh = first & reciprocal
        table["Reciprocal"] = rbh
    unique = table[~table.Isoform_duplicate]
    high = unique.groupby("Gene_Q").Bitscore_Q2R.transform("max")
    tied = unique[unique.Bitscore_Q2R == high].Gene_Q
    table["Ambiguous"] = table.Gene_Q.isin(tied[tied.duplicated()])
    table["Selected"] = rbh if mode == "reciprocal" else first
    if mode == "candidates":
        # Prefer the highest ranked distinct reference gene that points back
        # to the query. A non-first hit with reverse support is not an RBH.
        candidates = table.loc[~table.Isoform_duplicate & reciprocal]
        supported = candidates.drop_duplicates("Gene_Q")
        table.loc[table.Gene_Q.isin(supported.Gene_Q), "Selected"] = False
        table.loc[supported.index, "Selected"] = True
    table["Support"] = "Forward"
    if reverse is not None:
        table.loc[reciprocal, "Support"] = "Reverse_supported"
        table.loc[rbh, "Support"] = "RBH"
    table["Mode"] = mode
    table["Candidate_rank"] = table.groupby("Gene_Q").cumcount()+1
    return table


def match(query, reference, args, prefix, default):
    mode, k = settings(args, default)
    legacy = args.algorithm_version == "legacy"
    with tempfile.TemporaryDirectory(prefix="gsaeval_csq2sp_proteins_") as tmp:
        a = getProt(query, Path(tmp)/"query", False, legacy)
        b = getProt(reference, Path(tmp)/"ref", False, legacy)
        forward = hits(a, b, args.threads, k, legacy)
        reverse = hits(b, a, args.threads, k, legacy) if mode != "forward" else None
    evidence = choose(forward, reverse, reference, mode)
    evidence["Algorithm_version"] = args.algorithm_version
    with atomic_text(str(prefix)+".homology.tsv") as out:
        evidence.to_csv(out, sep="\t", index=False, na_rep="NA")
    return evidence.loc[evidence.Selected, HIT_COLUMNS[:3]]


def read_table(file):
    data = pd.read_csv(file, sep="\t", comment="#", names=["gene1", "gene2"], usecols=[0, 1],
                       dtype=str, keep_default_na=False)
    if len(data) and tuple(data.iloc[0].str.lower()) in {
            ("genea", "geneb"), ("gene_q", "gene_r"), ("gene1", "gene2")}:
        data = data.iloc[1:]
    return data.drop_duplicates().reset_index(drop=True)
