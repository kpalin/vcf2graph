import json
import logging as log
import re
from typing import Tuple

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
        start = int(POS)
        end = get_sv_end(start,REF, ALT, INFO) +1
        #end = start + LEN + 1
        g.add_del(CHROM, start, end, ID)
    elif "SVTYPE=INS" in INFO:
        g.add_ins(CHROM, int(POS), None, ID)
    elif "SVTYPE=DUP" in INFO:
        g.add_dup(CHROM, int(POS), None, ID)
    elif "SVTYPE=INV" in INFO:
        #LEN = get_sv_length(REF, ALT, INFO)
        start = int(POS)
        #end = start + abs(LEN) - 1
        end = get_sv_end(start,REF, ALT, INFO) - 1
        g.add_inv(CHROM, start, end, ID)

    else:
        log.warning(f"Unknown SVTYPE: {CHROM}:{POS} {ID} {INFO}")


def get_sv_end(start:int,REF:str, ALT:str, INFO:str)->int:
    INFO=INFO.split(";")
    end = None
    svlen_pat = re.compile(r"^SVLEN=([-+]?\d+)$")
    end_pat = re.compile(r"^END=([-+]?\d+)$")

    for i in INFO:    
        
        m = end_pat.match(i)
        if m:
            end = int(m.group(1))
            return end
            ends.append(end)
    
    ends = []
    for i in INFO:
        m = svlen_pat.match(i)
        if m:
            LEN = int(m.group(1))
            end = start+abs(LEN)
            
            return end
            ends.append(end)

        
    
    #if     len(set(REF + ALT) - set("ACGTN")) == 0:
    assert  (
        len(set(REF + ALT) - set("ACGTN")) == 0
    ), f"No SVLEN in INFO {INFO} and REF: {REF} ALT: {ALT}"
    LEN = len(REF) - len(ALT)
    end=start+int(LEN)
    return end
    ends.append(end)
    print(set(ends))
    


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


def parse_pos_string(pos_str: str) -> Tuple[str, int, int]:
    import re

    m = re.match(r"([^:]+):([0-9]+)(-([0-9]+))?$", pos_str)
    if m is None:
        raise ValueError(("Invalid region format!", pos_str))
    chrom, start, _, end = m.groups()
    start = int(start)
    if end is None:
        end = start
    else:
        end = int(end)
    if start > end:
        raise ValueError(("Invalid region limits", chrom, start, end))
    return chrom, start, end


def report_ball(args):
    g = BreakpointGraph(injson=args.graph)
    import re

    _path_name_cache = set()
    final_coord = re.compile(r":([^:]+):([0-9]+)-([0-9]+)$")
    with open(args.output, "wt", encoding="utf-8") as outf:
        for pos_str in args.position:
            chrom, pos, end_pos = parse_pos_string(pos_str.strip())
            pos = int(pos)
            for path_name, path in g.paths_from(
                chrom, pos, end_pos, max_distance=args.max
            ).items():
                log.info(str(path))
                if args.skip_ref and path_name in ("ref", "refp"):
                    continue

                # path_name = f"{chrom}:{pos}:" + str(path)
                # out_line = tgt_chrom, tgt_start, tgt_end, path_name, min_max_distance
                for region in path:
                    assert int(region[1]) >= 0, (region, pos_str)
                    assert region[1] <= region[2], (region, pos_str)
                    assert (
                        region[0] == chrom and region[1] <= end_pos and region[2] >= pos
                    ) or region[2] - region[1] <= args.max, (region, pos_str)
                final_path_coord = final_coord.search(path_name)
                if final_path_coord is None:
                    final_path_coord = (None, chrom, pos, end_pos)
                    if path_name not in _path_name_cache:
                        _path_name_cache.add(path_name)
                        log.info(f"New path name: {path_name}")
                assert int(final_path_coord[2]) <= int(
                    final_path_coord[3]
                ), final_path_coord
                outf.writelines(
                    "\t".join(map(str, region))
                    + f"\t{path_name}\t{pos_str}\t{final_path_coord[1]}\t{final_path_coord[2]}\t{final_path_coord[3]}\n"
                    for region in path
                )


def graph_to_breakpoint_bed(args):
    g = BreakpointGraph(injson=args.graph)
    from .bpgraph import EdgeType

    def adjacent_seq_length(g, n):
        for adj_n, adj_e in g.G[n].items():
            if EdgeType.SEQ.value in adj_e:
                seq_edge = adj_e[EdgeType.SEQ.value]
                src_node, tgt_node = (
                    g.G.nodes[seq_edge["source"]],
                    g.G.nodes[seq_edge["target"]],
                )
                seq_length = abs(tgt_node["p"] - src_node["p"]) + 1
                assert seq_length > 0
                return seq_length
        assert False, f"Node {n} doesn't have adjacent sequence"

    ligations = (
        (s, t, d)
        for s, t, k, d in g.G.edges(data=True, keys=True)
        if k == EdgeType.LIG.value
    )
    outs = []
    for s, t, d in ligations:
        # To be counted, ligation must be either different chromosomes or further than args.distance
        # and both ligated segments must be at least args.distance long without breaks
        s_node, t_node = g.G.nodes[s], g.G.nodes[t]
        if (
            s_node["c"] == t_node["c"]
            and abs(s_node["p"] - t_node["p"]) <= args.distance
        ):
            log.info(f"Skpping close by ligation {s}-{t}")
            continue
        # Are the adjacent sequences long enough
        s_length, t_length = adjacent_seq_length(g, s), adjacent_seq_length(g, t)
        if min(s_length, t_length) < args.distance:
            log.info(
                f"Skipping break at {s}-{t} for short adjacent sequences {s_length}bp or {t_length}bp"
            )
            break
        else:
            log.info("Reporting: " + str(d))
            log.info(str(s_node))
            log.info(str(t_node))

            for n in [s_node, t_node]:
                if n["is_pter"]:
                    s = f"{n['c']}\t{n['p']}\t{n['p']+1}\t{args.sample_name}\t-\t{d['variant']}\n"
                else:  # qterminal sequence
                    s = f"{n['c']}\t{n['p']-1}\t{n['p']}\t{args.sample_name}\t+\t{d['variant']}\n"
                outs.append(s)

    with open(args.output, "wt", encoding="utf-8") as outf:
        outf.writelines(outs)


def report_all_pairs(args):
    g = BreakpointGraph(injson=args.graph)

    if args.min_ref is None:
        min_ref = args.max
    else:
        min_ref = int(args.min_ref)

    with open(args.output, "wt", encoding="utf-8") as outf:
        outf.write("#{}\n".format("\t".join(BedpeRegion._fields)))
        outf.writelines(
            "\t".join(map(str, r)) + "\n"
            for r in g.all_pairs_shortest(
                max_distance=args.max, min_ref_distance=min_ref
            )
        )
