from argparse import ArgumentParser
from .cmds import create_graph, report_ball, report_all_pairs, graph_to_breakpoint_bed
import sys


def main(argv=None):
    if not argv:
        argv = sys.argv[1:]
    parser = ArgumentParser(
        prog="vcfgraph",
        description="""Tool to find paths in Structural Variant calls that bring distant genomic regions close together.
        
        The input is given as bedpe or vcf files and are converted to a graph (visualiziable in cytoscape).
        From this graph you can query all locations within given distance from a given candidate genomic location or
        all genomic regions that are further than given distance in the reference but within given distance
        in the variant genome.""",
    )
    parser.add_argument(
        "-V",
        "--verbose",
        default=False,
        action="store_true",
        help="Be more verbose with output",
    )

    subparsers = parser.add_subparsers(
        dest="command", help="sub-command help", required=True
    )

    # Create the parser for the "run" command
    parser_create = subparsers.add_parser("create", help="Create breakpoint graph")
    parser_create.add_argument(
        "--reference", help="Reference genome file", required=True
    )
    parser_create.add_argument(
        "--vcf", help="VCF file with the structural variants to include"
    )
    parser_create.add_argument(
        "--bedpe", help="VCF file with the structural variants to include"
    )
    parser_create.add_argument(
        "--dot", help="Dot output for the graph. Either dot or laid out figure"
    )
    parser_create.add_argument(
        "--PASSonly",
        help="´Filter VCF variants. Use only variants with FILTER column having PASS",
        action="store_true",
    )
    parser_create.add_argument(
        "--output", help="Output file [default:%(default)s]", default="/dev/stdout"
    )

    parser_create.set_defaults(func=create_graph)

    parser_ball = subparsers.add_parser(
        "span", help="Calculate distances from given genomic position after SVs."
    )
    parser_ball.add_argument("--graph", help="Input graph", required=True)
    parser_ball.add_argument(
        "--skip_ref",
        help="Do not report pure reference area",
        default=False,
        action="store_true",
    )
    parser_ball.add_argument(
        "--max",
        help="Maximum distance to report. (Radius of the ball) [default:%(default)d]",
        default=2000000,
        type=int,
    )

    parser_ball.add_argument(
        "--output", help="Output file [default:%(default)s]", default="/dev/stdout"
    )
    parser_ball.add_argument(
        "position",
        help="Genomic positions from where to calculate the paths/distances. (e.g. chr1:123 or chr2:345-678)",
        nargs="+",
    )
    parser_ball.set_defaults(func=report_ball)

    parser_2bed = subparsers.add_parser(
        "graph2bpbed",
        help="Output the variants in graph as pairs of breakpoints in bed file (stranded).",
    )
    parser_2bed.add_argument("--graph", help="Input graph", required=True)
    parser_2bed.add_argument(
        "--distance",
        help="Minimum non-SV length on both sides of the breakpoint in bp [default:%(default)d]",
        default=5000,
        type=int,
    )
    parser_2bed.add_argument(
        "--sample_name", help="Sample name [default:%(default)s]", default="SAMPLE"
    )

    parser_2bed.add_argument(
        "--output", help="Output file [default:%(default)s]", default="/dev/stdout"
    )
    parser_2bed.set_defaults(func=graph_to_breakpoint_bed)

    parser_pairs = subparsers.add_parser(
        "all_pairs",
        help="Calculate (minimum) distances between all (connected) pairs of genomic regions",
    )
    parser_pairs.add_argument("--graph", help="Input graph", required=True)
    parser_pairs.add_argument(
        "--max",
        help="Maximum distance to report. (Radius of the ball) [default:%(default)d]",
        default=2000000,
        type=int,
    )
    parser_pairs.add_argument(
        "--min_ref",
        help="Minimum reference distance to report. (Radius of the ball)",
    )
    parser_pairs.add_argument(
        "--output",
        help="Output bedpe file with header. `feature_name` describes the path, `min_distance` the sequence length between the two regions over the path, `ref_distance` is distance between the two regions in reference genome (or '.' if not in same contig) [default:%(default)s]",
        default="/dev/stdout",
    )

    parser_pairs.set_defaults(func=report_all_pairs)

    #    parser.add_argument('name', help="The user's name.")
    argv = parser.parse_args(argv)

    import logging

    if argv.verbose:
        logging.basicConfig(
            level=logging.INFO,
            format="%(asctime)s:%(funcName)s:%(levelname)s:%(message)s",
        )

    # Check if a subcommand was provided

    if hasattr(argv, "func"):
        argv.func(argv)
    else:
        parser.print_help()


if __name__ == "__main__":
    main()
