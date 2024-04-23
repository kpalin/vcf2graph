from argparse import ArgumentParser
from .cmds import create_graph, report_ball, report_all_pairs
import sys


def main(argv=None):
    if not argv:
        argv = sys.argv[1:]
    parser = ArgumentParser(prog="vcfgraph")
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
    parser_create = subparsers.add_parser("create", help="Create breakpointg graph")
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
    parser_create.add_argument("--output", help="Output file", default="/dev/stdout")
    parser_create.set_defaults(func=create_graph)

    parser_ball = subparsers.add_parser(
        "span", help="Calculate distances from given genomic position after SVs"
    )
    parser_ball.add_argument("--graph", help="Input graph", required=True)
    parser_ball.add_argument(
        "--max",
        help="Maximum distance to report. (Radius of the ball)",
        default=2000000,
        type=int,
    )
    parser_ball.add_argument("--output", help="Output file", default="/dev/stdout")
    parser_ball.add_argument(
        "position",
        help="Genomic positions from where to calculate the paths/distances. (e.g. chr1:123)",
        nargs="+",
    )
    parser_ball.set_defaults(func=report_ball)

    parser_pairs = subparsers.add_parser(
        "all_pairs",
        help="Calculate (minimum) distances between all (connected) pairs of genomic regions",
    )
    parser_pairs.add_argument("--graph", help="Input graph", required=True)
    parser_pairs.add_argument(
        "--max",
        help="Maximum distance to report. (Radius of the ball)",
        default=2000000,
        type=int,
    )
    parser_pairs.add_argument(
        "--output", help="Output bedpe file", default="/dev/stdout"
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
