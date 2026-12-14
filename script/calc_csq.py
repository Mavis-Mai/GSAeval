import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from csq_inputs import add_version
from csq_homology import read_table
from csq_pairs import csq_calculation2db, csq_calculation
from csq_oneStep import busco_table
from loaddata import load_junction_data, load_busco_junction_data


def main(args_list=None):
    import argparse
    parser = argparse.ArgumentParser(description='Quick Splice Conservation Score (qSCS) calculation',
                formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('-a', '--annot_a', required=True, 
                help='For the library of the species.')
    parser.add_argument('-A', '--annot_A', 
                help='For the library of the second species, please correspond to the gene pair file.')
    parser.add_argument( '-b','--busco_lib', 
                help='The library of high conservation BUSCO genes.')
    parser.add_argument('-p', '--pairs',  
                help='The gene pair file has two gene ids on each line, separated by tabs')
    parser.add_argument('-l','--busco_table', default="full_table.tsv", 
                help='Detailed information of the busco corresponding table for proteins')
    parser.add_argument('-w', '--weight_type', default='plant',
                help='Based on the species input, select plant or animal weight coefficients to calculate CSQ.[plant or animal]]')
    parser.add_argument('-o', '--output', default='output', 
                       help='output file')
    add_version(parser)
    args = parser.parse_args(args_list)
    legacy = args.algorithm_version == "legacy"
    a = load_junction_data(args.annot_a, legacy)
    if args.pairs:
        b = load_junction_data(args.annot_A, legacy) if args.annot_A else a
        csq_calculation2db(a, b, read_table(args.pairs), args.output, args.weight_type, args.algorithm_version)
    elif args.busco_lib:
        b = load_busco_junction_data(args.busco_lib, legacy)
        csq_calculation(a, b, busco_table(args.busco_table), args.output, args.weight_type, args.algorithm_version)
    else:
        parser.error("Specify --pairs or --busco_lib")


if __name__ == "__main__":
    main()
