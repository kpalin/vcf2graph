import json
import logging as log
import re

from .bpgraph import BreakpointGraph, BedpeRegion

t = r"[ACGTacgtNn]+"
p = r"[^ :]+:\d+"
bnd_re = re.compile(
    f"{t}\[(?P<left_right>{p})\[|"
    f"{t}\](?P<left_left>{p})\]|"
    f"\](?P<right_left>{p})\]{t}|"
    f"\[(?P<right_right>{p})\[{t}|"
)


def parse_vcf_variant(g: BreakpointGraph, vcf_line: str, only_PASS=False) -> None:
    parts = vcf_line.strip().split()
    if len(parts) == 0:
        return
    CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO = parts[:8]
    if only_PASS and FILTER != "PASS":
        return
    log.info(f"Adding: {CHROM}:{POS} {ALT} {INFO}")
    pos = int(POS)
    if ID == ".":
        ID = f"{CHROM}:{POS}:{ALT}"
    if "SVTYPE=BND" in INFO:
        m = bnd_re.match(ALT)
        if not m:
            log.error(f"Could not parse BND: {ALT}")
            return
        if m.group("left_right"):
            chrom2, pos2 = m.group("left_right").split(":")

            left1, left2 = True, False
        elif m.group("left_left"):
            chrom2, pos2 = m.group("left_left").split(":")

            left1, left2 = True, True
        elif m.group("right_left"):
            chrom2, pos2 = m.group("right_left").split(":")

            left1, left2 = False, True
        elif m.group("right_right"):
            chrom2, pos2 = m.group("right_right").split(":")

            left1, left2 = False, False
        pos2 = int(pos2)
        g.add_bnd(CHROM, pos, left1, chrom2, pos2, left2, ID)

    elif "SVTYPE=DEL" in INFO:
        LEN = abs(get_sv_length(REF, ALT, INFO))
        start = int(POS)
        end = start + LEN + 1
        g.add_del(CHROM, start, end, ID)
    elif "SVTYPE=INS" in INFO:
        g.add_ins(CHROM, int(POS), None, ID)
    elif "SVTYPE=DUP" in INFO:
        g.add_dup(CHROM, int(POS), None, ID)
    elif "SVTYPE=INV" in INFO:
        LEN = get_sv_length(REF, ALT, INFO)
        start = int(POS)
        end = start + abs(LEN) - 1
        g.add_inv(CHROM, start, end, ID)

    else:
        log.warning(f"Unknown SVTYPE: {CHROM}:{POS} {ID} {INFO}")


def get_sv_length(REF, ALT, INFO):
    m = re.search(r"SVLEN=([-+]?\d+)", INFO)
    if m:
        LEN = int(m.group(1))
    else:
        assert (
            len(set(REF + ALT) - set("ACGTN")) == 0
        ), f"No SVLEN in INFO {INFO} and REF: {REF} ALT: {ALT}"
        LEN = len(REF) - len(ALT)

    return LEN


def parse_bedpe_variant(g: BreakpointGraph, bedpe_line: str) -> None:
    parts = bedpe_line.strip().split()
    if len(parts) == 0:
        return
    CHROM1, BEGIN1, END1, CHROM2, BEGIN2, END2, ID, _, STRAND1, STRAND2, SVTYPE = parts[
        :11
    ]

    if CHROM1.startswith("#") or (
        CHROM1.lower() == "chrom1" and CHROM2.lower() == "chrom2"
    ):
        return
    POS1, POS2 = (
        (int(BEGIN1) + int(END1)) // 2,
        (int(BEGIN2) + int(END2)) // 2,
    )  # Zero based coordinates in bedpe
    log.info(f"Adding: {CHROM1}:{POS1} <-> {CHROM2}:{POS2}")

    if ID == ".":
        ID = f"{CHROM1}:{BEGIN1}:{CHROM2}:{BEGIN2}:{SVTYPE}"

    if CHROM1 == CHROM2 and POS2 <= POS1 and SVTYPE == "DEL":
        log.warning("Overlapping breakends:" + " ".join(parts))
        return None
    if SVTYPE in ("BND", "TRA"):
        left1 = STRAND1 == "+"
        left2 = STRAND2 == "+"
        if not left1:
            POS1 += 1
        if not left2:
            POS2 += 1
        assert STRAND1 in "+-" and STRAND2 in "+-", (STRAND1, STRAND2, ID)
        g.add_bnd(CHROM1, POS1, left1, CHROM2, POS2, left2, ID)

    elif SVTYPE == "DEL":
        g.add_del(CHROM1, POS1, POS2 + 1, ID)
    elif SVTYPE == "INS":
        g.add_ins(CHROM1, POS1, None, ID)
    elif SVTYPE == "DUP":
        g.add_dup(CHROM1, POS1, None, ID)
    elif SVTYPE.endswith("INV"):
        g.add_inv(CHROM1, POS1, POS2 - 1, ID)

    else:
        log.warning(
            f"Unknown SVTYPE: {CHROM1}:{BEGIN1}:{CHROM2}:{BEGIN2}:{SVTYPE} {ID}"
        )


def create_graph(args):
    # log = logging.getLogger(__name__)
    # print("Creating breakpoint graph")
    def open_readline(path, mode):
        if str(path).endswith(".gz"):
            import gzip

            return gzip.open(path, mode)
        else:
            return open(path, mode)
        raise ValueError()

    try:
        g = BreakpointGraph(fai=args.reference)

        if args.vcf:
            for vcf_line in open_readline(args.vcf, "rt"):
                vcf_line = vcf_line.strip()
                if len(vcf_line) == 0 or vcf_line.startswith("#"):
                    continue

                parse_vcf_variant(g, vcf_line, args.PASSonly)
        if args.bedpe:
            for bedpe_line in open_readline(args.bedpe, "rt"):
                bedpe_line = bedpe_line.strip()
                if len(bedpe_line) == 0 or bedpe_line.startswith("#"):
                    continue

                parse_bedpe_variant(g, bedpe_line)

        assert g.validate()

    except AssertionError as e:
        log.error(f"Error parsing variant: {e}")
        json.dump(g.cytoscape_data(), open("error.json", "wt"), indent=2)
        raise
    if args.dot:
        g.to_graphviz(args.dot)
    json.dump(g.cytoscape_data(), open(args.output, "wt"), indent=2)


def report_ball_test(args):
    import networkx as nx

    g = nx.MultiGraph()
    g.add_edge(1, 2, key=1, weight=1)
    g.add_edge(2, 3, key=2, weight=20)
    g.add_edge(2, 3, key=1, weight=1)

    g.add_edge(1, 2, key=2, weight=3)

    from .bpgraph import dijkstra_single_alternating

    print("Real Dijkstra:")
    print(nx.single_source_dijkstra(g, 1))
    print("paths:", nx.single_source_dijkstra_path(g, 1))

    print("Alternating Dijkstra:")
    dist, pred, paths = dijkstra_single_alternating(g, 1)
    print("Distances:", dist)
    print("predecessors:", pred)
    print("paths:", paths)


def report_ball(args):
    g = BreakpointGraph(injson=args.graph)
    with open(args.output, "wt", encoding="utf-8") as outf:
        for pos_str in args.position:
            chrom, pos = pos_str.strip().split(":")
            pos = int(pos)
            for path_name, path in g.paths_from(
                chrom, pos, max_distance=args.max
            ).items():
                log.info(str(path))
                if args.skip_ref and path_name in ("ref", "refp"):
                    continue

                # path_name = f"{chrom}:{pos}:" + str(path)
                # out_line = tgt_chrom, tgt_start, tgt_end, path_name, min_max_distance
                for region in path:
                    assert int(region[1]) >= 0, (region, pos_str)
                    assert region[1] <= region[2], (region, pos_str)
                    assert region[2] - region[1] <= args.max, (region, pos_str)
                outf.writelines(
                    "\t".join(map(str, region)) + f"\t{path_name}\t{pos_str}\n"
                    for region in path
                )


def report_all_pairs(args):
    g = BreakpointGraph(injson=args.graph)

    if args.min_ref is None:
        min_ref = args.max
    else:
        min_ref = args.min_ref

    with open(args.output, "wt", encoding="utf-8") as outf:
        outf.write("#{}\n".format("\t".join(BedpeRegion._fields)))
        outf.writelines(
            "\t".join(map(str, r)) + "\n"
            for r in g.all_pairs_shortest(
                max_distance=args.max, min_ref_distance=min_ref
            )
        )
