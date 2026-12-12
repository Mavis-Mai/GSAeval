#!/usr/bin/env python3
"""Evaluate structural perturbations on family-disjoint BUSCO protein pairs."""
import argparse
import copy
import hashlib
import resource
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"script"))
from csq_calculation import COMPONENTS, WEIGHTS, calc_csq
from loaddata import load_busco_junction_data


def variants(record, partner=None):
    """Keep spliced DNA constant for boundary shifts and block merge/split."""
    sizes = [b[1] for b in record["cds"]]
    fragments = record["seq"]
    start = record["cds"][0][0]

    def change(pieces):
        altered = copy.deepcopy(record)
        altered["seq"] = pieces
        altered["cds_len"] = sum(map(len, pieces))
        altered["cds_count"] = len(pieces)
        altered["cds"] = []
        phase = start
        for i, piece in enumerate(pieces):
            altered["cds"].append([phase, len(piece), "AG" if i else ".",
                                   "GT" if i+1 < len(pieces) else "."])
            phase = (phase-len(piece)) % 3
        return altered

    candidates = [i for i in range(1,len(sizes)-2) if min(sizes[i:i+2]) > 39]
    if not candidates:
        return
    i = candidates[len(candidates)//2]
    both = fragments[i]+fragments[i+1]
    before, after = fragments[:i], fragments[i+2:]
    for shift in (1,2,3,6,9,30,-1,-2,-3,-6,-9,-30):
        k = sizes[i]+shift
        shifted = change(before+[both[:k],both[k:]]+after)
        for block, original in zip(shifted["cds"],record["cds"]):
            block[2:] = original[2:]
        yield f"shift_{shift:+d}", shifted
    yield "skip_CDS", change(before+fragments[i+1:])
    yield "merge_CDS", change(before+[both]+after)
    k = sizes[i]//2
    yield "split_CDS", change(before+[fragments[i][:k],fragments[i][k:]]+fragments[i+1:])
    yield "truncation", change(fragments[1:])
    yield "gene_split", change(fragments[:max(2,len(fragments)//2)])
    if partner is not None:
        # A synthetic frame-preserving fusion to a separate family.
        joined = list(fragments)
        tail = (sum(sizes)-start) % 3
        if tail:
            joined[-1] = joined[-1][:-tail]
        if joined[-1]:
            other = list(partner["seq"])
            other[0] = other[0][partner["cds"][0][0]:]
            if other[0]:
                yield "gene_fusion", change(joined+other)
    yield "frameshift", change(before+[fragments[i][1:]]+fragments[i+1:])
    yield "duplication", change(before+[fragments[i]]+fragments[i:])
    broken = copy.deepcopy(record)
    broken["cds"][i][3] = "CC"
    yield "donor", broken


def evaluate(data, weight):
    results = []
    for error, group in data.groupby("error"):
        for metric in ("Legacy_CSQ", "CSQ", "Intron_position_score", "Worst_local_score",
                       *COMPONENTS, *["without_"+key for key in COMPONENTS]):
            pairs = group.pivot(index=["family", "split"], columns="class", values=metric).dropna()
            calibration = pairs.loc[pairs.index.get_level_values("split") == "calibration"]
            test = pairs.loc[pairs.index.get_level_values("split") == "test"]
            n = len(test)
            if not len(calibration) or not n:
                continue
            cutoff = calibration.clean.quantile(.05)
            ranks = rankdata(np.r_[test.clean, test.altered])
            auc = (ranks[:n].sum()-n*(n+1)/2)/(n*n)
            results.append(dict(error=error, metric=metric, weight=weight, test_families=n,
                                threshold=cutoff, AUROC=auc, recall=(test.altered < cutoff).mean(),
                                FPR=(test.clean < cutoff).mean(),
                                paired_win=(test.clean > test.altered).mean()))
    return pd.DataFrame(results)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("busco_lib")
    parser.add_argument("-o", "--output", type=Path, required=True)
    parser.add_argument("--families", type=int, default=100)
    parser.add_argument("-w", "--weight", choices=WEIGHTS, default="plant")
    args = parser.parse_args(argv)
    started = time.perf_counter()
    groups = load_busco_junction_data(args.busco_lib)
    rows = []
    weights = np.asarray(WEIGHTS[args.weight])
    families = sorted(groups, key=lambda x: hashlib.sha256(x.encode()).digest())
    def partition(family):
        return "test" if int(hashlib.sha256(family.encode()).hexdigest(),16) % 2 else "calibration"

    partners = {split: [(family, groups[family][name]) for family in families if partition(family)==split
                        for name in sorted(groups[family])[:1] if groups[family][name]["cds_len"] < 2000]
                for split in ("test","calibration")}
    tested = 0
    for family in families:
        ref = groups[family]
        ids = sorted(k for k, r in ref.items() if 4 <= len(r["cds"]) <= 25 and r["cds_len"] < 4500)
        if len(ids) < 2:
            continue
        a, b = (ref[k] for k in ids[:2])
        split = partition(family)
        other = next((r for key,r in partners[split] if key != family), None)
        changes = list(variants(a,other))
        if not changes:
            continue
        tested += 1
        baseline = calc_csq(a,b,args.weight,"2.0")
        for error, altered in changes:
            for label, score in [("clean", baseline), ("altered", calc_csq(altered,b,args.weight,"2.0"))]:
                values = np.asarray([score[c] for c in COMPONENTS])
                leave_out = (weights @ values - weights*values)/(weights.sum()-weights)
                rows.append({"family":family,"query":ids[0],"reference":ids[1],"error":error,
                             "split":split,"class":label,**score,
                             **dict(zip(["without_"+key for key in COMPONENTS],leave_out))})
        if tested >= args.families:
            break
    if not rows:
        parser.error("No qualifying families")
    data = pd.DataFrame(rows)
    summary = evaluate(data, args.weight)
    args.output.mkdir(parents=True,exist_ok=True)
    data.to_csv(args.output/"pairs.tsv",sep="\t",index=False)
    summary.to_csv(args.output/"metrics.tsv",sep="\t",index=False)
    print(data.groupby("split").family.nunique())
    print(f"elapsed_seconds={time.perf_counter()-started:.2f} peak_RSS_KiB={resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}")


if __name__ == "__main__":
    main()
