import sys
from pathlib import Path
import argparse
import os
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

sys.path.insert(0, str(Path(__file__).parent))
from csq_inputs import add_version
from loaddata import load_junction_data
from csq_oneStep import build_junciton_lib
from csq_reports import report_pairs
from csq_homology import add_homology, hits, match, read_table, settings
from csq_pairs import csq_calculation2db


def single_diamond_blast(seq_q, seq_r, threads, k=2):
    table = hits(seq_q, seq_r, threads, k).drop_duplicates("Gene_Q")
    return table[["Gene_Q", "Gene_R", "Bitscore_Q2R"]]


def reciprocal_diamond_blast(seq_q, seq_r, threads, k=1, program="blastp",
                             out_tsv="reciprocal_pairs.tsv"):
    if program != "blastp":
        raise ValueError("CSQ reciprocal searches require blastp")
    forward = single_diamond_blast(seq_q, seq_r, threads, k)
    reverse = single_diamond_blast(seq_r, seq_q, threads, k).rename(
        columns={"Gene_Q": "Gene_R", "Gene_R": "Gene_Q", "Bitscore_Q2R": "Bitscore_R2Q"})
    pairs = forward.merge(reverse, on=["Gene_Q", "Gene_R"])
    pairs.to_csv(out_tsv, sep="\t", index=False)
    return pairs


def drawdenstiy(file):
    if not os.path.isfile(file) or os.path.getsize(file) == 0:
        print(f"No CSQ records in {file}; skip density plot.")
        return
    dataset1=pd.read_csv(file,sep="\t",header=0)
    if dataset1.empty or dataset1['CSQ'].dropna().empty:
        print(f"No CSQ records in {file}; skip density plot.")
        return
    if dataset1.CSQ.nunique() < 2:
        return
    rs_95=dataset1['CSQ'].quantile(0.25)
    plt.figure(figsize=(6, 4)) 
    ax=sns.kdeplot(
        data=dataset1,
        x='CSQ',
        #fill=True,
        color='gray',
        alpha=0.5,)
    if not ax.lines:
        print(f"CSQ values in {file} are too few or degenerate to draw a density curve; skip.")
        plt.close()
        return
    line = ax.lines[0]
    y = line.get_ydata()
    max_density = y.max()
    plt.axvline(rs_95, color='red', linestyle=':', alpha=0.3)
    plt.text(x=rs_95-0.1,y=max_density*0.75,s=f'Q1:{rs_95:.2}')
    plt.savefig("CSQ-density.png")
    plt.savefig("CSQ-density.svg")
    plt.close()
    return True


def main(args_list=None):
    parser = argparse.ArgumentParser(description='Process GTF and genome files to extract splice site information.',
            formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('-f', '--query_fasta', required=True, help='Input query genome FASTA file (required)')
    parser.add_argument('-g', '--query_gtf', required=True, help='Input query GTF annotation file (required)')
    parser.add_argument('-F', '--ref_fasta', required=True, help='Input reference genome FASTA file (required)')
    parser.add_argument('-G', '--ref_gtf', required=True, help='Input reference GTF annotation file (required)')
    parser.add_argument('-w', '--weight_type', choices=['plant', 'animal'], required=True, help='Based on the species input, select plant or animal weight coefficients to calculate CSQ.[plant or animal]]  (required)')
    parser.add_argument('-l', '--genepairs', help='Provide high-confidence gene pair information; \n\
                        If omitted, DIAMOND maps gene pairs using the selected alignment mode')
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--reciprocal', dest='reciprocal', action='store_true',
                       help='Enable reciprocal best-hit DIAMOND alignment (default)')
    group.add_argument('--no-reciprocal', dest='reciprocal', action='store_false',
                       help='Use one-way DIAMOND alignment')
    parser.set_defaults(reciprocal=None)
    add_version(parser)
    add_homology(parser)
    parser.add_argument('-d', '--type', choices=['CDS', 'exon'], default="CDS", help='mode:CDS or exon.')

    parser.add_argument('-t', '--threads', default=8, help='cpu number')
    parser.add_argument('--report', action="store_true",  default=False, help='Whether to generate report(.md)' )
    parser.add_argument('-o', '--output', default='output', help='output prefix')
    parser.add_argument('--fig_format',default="svg", help='The selection of graphic format. such as:svg, png, pdf')
    parser.add_argument('--debug', action='store_true', help='Enable debug mode')

    args = parser.parse_args(args_list)
    if args.reciprocal is not None and args.homology:
        parser.error("Use either --homology or --[no-]reciprocal")

    #读取数据
    print(args)
    db_query_file=build_junciton_lib(args.query_fasta,args.query_gtf,args.type,"query",args)
    db_ref_file=build_junciton_lib(args.ref_fasta,args.ref_gtf,args.type,"ref",args)
    version = args.algorithm_version
    db_query = load_junction_data(db_query_file, version == "legacy")
    db_ref = load_junction_data(db_ref_file, version == "legacy")
    if args.reciprocal is not None:
        args.homology = "reciprocal" if args.reciprocal else "forward"
    if args.genepairs:
        genepairs = read_table(args.genepairs)
        Path(args.output+".homology.tsv").unlink(missing_ok=True)
    else:
        genepairs = match(db_query, db_ref, args, args.output, "reciprocal")
        if args.homology == "reciprocal" or (not args.homology and version != "2.0"):
            evidence = pd.read_csv(args.output+".homology.tsv", sep="\t", dtype=str, keep_default_na=False)
            evidence.loc[evidence.Selected == "True", ["Gene_Q", "Gene_R", "Bitscore_Q2R", "Bitscore_R2Q"]].to_csv(
                "reciprocal_pairs.tsv", sep="\t", index=False)
    scores = csq_calculation2db(db_query, db_ref, genepairs, args.output, args.weight_type, version)
    plotted = drawdenstiy(scores)
    if args.report:
        mode = "manual" if args.genepairs else settings(args, "reciprocal")[0]
        report_pairs(scores, version, mode, plotted)


if __name__ == '__main__':
    main()
