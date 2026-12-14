import sys
from pathlib import Path
import argparse
import os 
import pandas as pd
import tempfile

sys.path.insert(0, str(Path(__file__).parent))
from build_junction_lib_v5 import (gff3_to_gtf, parse_gtf, merge_exons_cds,
                                   load_genome, process_transcript, write_tsv)
from loaddata import load_junction_data, load_busco_junction_data
from csq_reports import report_families
from csq_inputs import build_library, add_version
from csq_homology import getProt, hits
from csq_pairs import csq_calculation, csq_calculation_genepairs
from csq_inputs import DEFAULT_VERSION, metadata_path


def busco_table(busco_txt:"full_table.tsv"):
    busco_info=pd.read_csv(busco_txt,dtype=str,keep_default_na=False,sep="\t",comment="#",names=["busco_id","status","gene_id","score","length"],usecols=[0, 1, 2, 3, 4])
    genelist=busco_info[["gene_id","busco_id"]]
    genelist=genelist.fillna("0")
    return genelist

def build_junciton_lib(fasta,gtf,type,output,args):
    if getattr(args, "algorithm_version", DEFAULT_VERSION) != "legacy":
        return build_library(fasta, gtf, type, f"{output}_lib.tsv")
    metadata_path(f"{output}_lib.tsv").unlink(missing_ok=True)
    with tempfile.TemporaryDirectory(prefix="csq_gtf_") as tmp:
        outputgtf = str(Path(tmp)/"converted.gtf")
        gff3_to_gtf(gtf, outputgtf)
        transcripts, exons, cdses = parse_gtf(outputgtf, args)

    if not transcripts:
        print("Error: No transcripts found in GTF/GFF file!", file=sys.stderr)
        sys.exit(1)
    
    if type=="exon":
        merged_exons = merge_exons_cds(exons, cdses)
    else:
        merged_exons = merge_exons_cds({}, cdses)
    
    # 加载基因组
    print("Loading genome sequence...", file=sys.stderr)
    genome = load_genome(fasta)
    print(f"Loaded {len(genome)} chromosomes", file=sys.stderr)

    # 处理每个transcript
    outputfile=f"{output}_lib.tsv"
    results=process_transcript(transcripts,merged_exons,genome,legacy=True)
    print(f"Writing results to {outputfile}...", file=sys.stderr)
    write_tsv(outputfile, results)
    print(f"Done! Processed {len(results)} transcripts.", file=sys.stderr)
    print(f"Sample output (first 3):", file=sys.stderr)
    for tr_id in sorted(results.keys())[:3]:
        print(results[tr_id], file=sys.stderr)
    return outputfile

def summarize(tsvfile,threshold_table,output,missinglist,lib,fasta,version=DEFAULT_VERSION):
    import csq_summarize as module
    args_list=['-i',tsvfile,'-o',output,'-t',threshold_table,'--miss',missinglist,'-b',lib,'-f',fasta,'--algorithm-version',version]
    module.main(args_list)
    
def diamond(seq_q, seq_r, threads=8, k=2, legacy=False):
    result = hits(seq_q, seq_r, threads, k, legacy).drop_duplicates("Gene_Q")
    pairs = []
    for query, target in zip(result.Gene_Q, result.Gene_R):
        family, sep, gene = target.partition("-")
        if not sep:
            raise ValueError(f"Invalid BUSCO sequence ID {target}")
        pairs.append((query, family, gene))
    return pd.DataFrame(pairs, columns=["gene_id", "busco_id_", "busco_gene"])


def check_count(genepairs,threshold_table):
    busco_num=len(set(genepairs["busco_id_"]))
    threshold_df=pd.read_csv(threshold_table,sep="\t")
    total_num=len(threshold_df)
    if not total_num:
        raise ValueError(f'Empty threshold table {threshold_table}')
    map_ratio=busco_num/total_num*100
    return map_ratio

def main(args_list=None):
    parser = argparse.ArgumentParser(
        description='Process GTF and genome files to extract splice site information.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    
    # 创建一个互斥组(--showdb 和其他参数互斥)
    group = parser.add_mutually_exclusive_group(required=True)
    
    # 选项1: 必须提供 -f/-g/-b 进行正常分析
    group.add_argument(
        '-f', '--fasta', 
        help='Input genome FASTA file (required for analysis mode)',
        metavar='FILE'
    )
    parser.add_argument(
        '-g', '--gtf', 
        help='Input GTF annotation file (required for analysis mode)',
        metavar='FILE'
    )
    parser.add_argument(
        '-b', '--library', 
        help='The highly conserved BUSCO gene library (eudicots/monocot/embryophyta)',
        metavar='LIB'
    )
    parser.add_argument('--debug', action='store_true', help='Enable debug mode')
    
    # 选项2: 只显示数据库(--showdb)
    group.add_argument(
        '--showdb', 
        action='store_true',
        help='List all included built-in databases and exit'
    )
    
    # 其他可选参数
    parser.add_argument(
        '-l', '--busco-table', 
        default=None,
        help='Detailed BUSCO protein table (e.g., full_table.tsv)',
        metavar='FILE'
    )
    parser.add_argument(
        '--max-target-seqs', 
        type=int,  # 修正好你的参数名
        default=2, 
        help='Maximum number of Diamond hits'
    )
    parser.add_argument(
        '-o', '--output', 
        default='output', 
        help='Output prefix'
    )
    parser.add_argument(
        '-d', '--type', 
        default="CDS", 
        choices=['CDS', 'exon'],
        help='Analysis mode: CDS or exon'
    )
    parser.add_argument('-w', '--weight_type', default='none',choices=['plant', 'animal'],
                help='Based on the species input, select plant or animal weight coefficients to calculate CSQ.[plant or animal]]')
    parser.add_argument(
        '--report',
        action="store_true", 
        default=False,
        help='Whether to generate report(.md)'
    )
    add_version(parser)
    parser.add_argument("-t", "--threads", type=int, default=8)
    args = parser.parse_args(args_list)
    if args.showdb:
        print("Plants: eudicots, monocot, embryophyta")
        print("Animals: aves, mammalia, sauropsida, actinopterygii, vertebrata")
        return
    if not args.gtf:
        parser.error("Analysis requires -g/--gtf")
    #读取数据
    outputfile=build_junciton_lib(args.fasta,args.gtf,args.type,args.output,args)
    dirpath = Path(__file__).parent.parent
    datasetpath=os.path.join(dirpath,"Dataset")
    libdict={
        "eudicots":(os.path.join(datasetpath,"v4_eudicots_odb12_lib.txt"),os.path.join(datasetpath,"v4_eudicots_odb12_threshold.txt"),"plant"),
        "monocot":(os.path.join(datasetpath,"v3_liliopsida_odb12_lib.txt"),os.path.join(datasetpath,"v3_liliopsida_odb12_threshold.txt"),"plant"),
        "embryophyta":(os.path.join(datasetpath,"v3_embryophyta_lib.txt"),os.path.join(datasetpath,"v3_embryophyta_odb12_threshold.txt"),"plant"),
        "aves":(os.path.join(datasetpath,"v3_Aves_lib.txt"),os.path.join(datasetpath,"v3_Aves_threshold.txt"),"animal"),
        "mammalia":(os.path.join(datasetpath,"v3_Mammalia_lib.txt"),os.path.join(datasetpath,"v3_Mammalia_threshold.txt"),"animal"),
        "sauropsida":(os.path.join(datasetpath,"v2_Sauropsida_lib.txt"),os.path.join(datasetpath,"v2_Sauropsida_threshold.txt"),"animal"),
        "vertebrata":(os.path.join(datasetpath,"v2_vertebrata_lib.txt"),os.path.join(datasetpath,"v2_vertebrata_threshold.txt"),"animal"),
        "actinopterygii":(os.path.join(datasetpath,"v3_actinopterygii_lib.txt"),os.path.join(datasetpath,"v3_actinopterygii_threshold.txt"),"animal")
    }

    if args.library in libdict:
        busco_lib, threshold_table, type = libdict[args.library]
    elif args.library and args.library != "auto":
        busco_lib, threshold_table = args.library+"_lib.txt", args.library+"_threshold.txt"
        if not (Path(busco_lib).is_file() and Path(threshold_table).is_file()):
            parser.error(f"Unknown database or missing custom database files for {args.library}")
        type = args.weight_type
    else:
        busco_lib = "auto"
    version = args.algorithm_version
    legacy = version == "legacy"
    a_data = load_junction_data(outputfile, legacy)
    given = busco_table(args.busco_table) if args.busco_table else None
    if busco_lib == "auto":
        choices = list(libdict) if given is not None else ["embryophyta", "vertebrata"]
    else:
        if type == "none":
            parser.error("Specify -w plant or animal for custom databases")
        choices = [args.library]
        libdict[args.library] = (busco_lib, threshold_table, type)
    best = None
    with tempfile.TemporaryDirectory(prefix="csq_busco_") as tmp:
        query = getProt(a_data, Path(tmp)/"query", False, legacy)
        for name in choices:
            lib, table, weight = libdict[name]
            refs = load_busco_junction_data(lib, legacy)
            if given is None:
                target = getProt(refs, Path(tmp)/"busco", True, legacy)
                pairs = diamond(query, target, args.threads, args.max_target_seqs, legacy)
                ratio = check_count(pairs, table)
            else:
                pairs = given
                ratio = len(set(given.busco_id).intersection(refs)) / max(len(refs), 1)
            if best is None or ratio > best[0]:
                best = (ratio, name, table, weight, refs, pairs)
    ratio, name, table, weight, refs, pairs = best
    if not ratio and len(choices) > 1:
        parser.error("No BUSCO matches for automatic database selection. Specify a database with -b.")
    calculate = csq_calculation if given is not None else csq_calculation_genepairs
    scores, missing = calculate(a_data, refs, pairs, args.output, weight, version)
    summarize(scores, table, args.output, str(Path(args.output).parent/"Missing_busco.id"),
              name, args.fasta, version)
    if args.report:
        report_families(args.output, version, name)


if __name__ == '__main__':
    main()
