from enum import Enum
from functools import cached_property
import json
from math import floor, inf

from typing import Dict, List, Optional, Tuple
import logging as log
import networkx as nx

from collections import namedtuple


Node = namedtuple("Node", ("chrom", "pos", "is_p_side"))

EdgeType = Enum("EdgeType", "SEQ LIG")


def node_to_str(node: Node) -> str:
    return f"{node.chrom}:{node.pos}{'p' if node.is_p_side else 'q'}"


def dijkstra_single_alternating(
    G, source, max_distance=None, weight="weight"
) -> Tuple[Dict, Dict, Dict]:
    """
    Applies modified Dijkstra's algorithm to find the shortest alternating key paths from a single
    source node to all other nodes in a graph.

    Args:
        G (networkx.MultiGraph): The input graph.
        source: The source node from which to find the shortest paths.
        max_distance (float): The maximum distance allowed for a path.

    Returns:
        Tuple[Dict, Dict, Dict]: A tuple containing three dictionaries:
            - distance: A dictionary mapping each node to its shortest distance from the source
              node.
            - predecessors: A dictionary mapping each node to its predecessor node in the shortest
              path.
            - paths: A dictionary mapping each node to the list of nodes in the shortest path from
              the source node.

    The predecessor and path dictionaries have lists of (u, k) tuples as values, where u is the
    vertex and k is the key of the edge comming into u. No adjacent keys in the path are equal.
    """
    predecessors = {(source, None): [(source, None)]}
    paths = {(source, None): [(source, None)]}

    def _length(u, v, data):
        return data[weight]

    distance = _dijkstra_multisource_alternating(
        G, [source], _length, predecessors, paths, max_distance
    )
    n_dist = {}
    n_pred = {}
    n_paths = {}
    for (n, k), d in distance.items():
        # assert that no adjacent keys in the path are equal
        # assert that no adjacent keys in the path are equal
        for i in range(1, len(paths[(n, k)])):
            assert paths[(n, k)][i - 1][1] != paths[(n, k)][i][1]

        if n not in n_dist or d < n_dist[n]:
            n_dist[n] = d
            n_pred[n] = predecessors[(n, k)]
            n_paths[n] = paths[(n, k)]
    # return distance, predecessors, paths
    return n_dist, n_pred, n_paths


def _dijkstra_multisource_alternating(
    G, sources, weight, pred=None, paths=None, cutoff=None, target=None
):
    """Uses Dijkstra's algorithm to find shortest weighted paths and alternatig edge keys (colors)

    Parameters
    ----------
    G : NetworkX graph

    sources : non-empty iterable of nodes
        Starting nodes for paths. If this is just an iterable containing
        a single node, then all paths computed by this function will
        start from that node. If there are two or more nodes in this
        iterable, the computed paths may begin from any one of the start
        nodes.

    weight: function
        Function with (u, v, data) input that returns that edge's weight
        or None to indicate a hidden edge

    pred: dict of lists, optional(default=None)
        dict to store a list of predecessors keyed by that node
        If None, predecessors are not stored.

    paths: dict, optional (default=None)
        dict to store the path list from source to each node, keyed by node.
        If None, paths are not stored.

    target : node label, optional
        Ending node for path. Search is halted when target is found.

    cutoff : integer or float, optional
        Length (sum of edge weights) at which the search is stopped.
        If cutoff is provided, only return paths with summed weight <= cutoff.

    Returns
    -------
    distance : dictionary
        A mapping from node to shortest distance to that node from one
        of the source nodes.

    Raises
    ------
    NodeNotFound
        If any of `sources` is not in `G`.

    Notes
    -----
    The optional predecessor and path dictionaries can be accessed by
    the caller through the original pred and paths objects passed
    as arguments. No need to explicitly return pred or paths.

    """
    G_succ = G._adj  # For speed-up (and works for both directed and undirected graphs)
    from heapq import heappop, heappush
    from itertools import count

    push = heappush
    pop = heappop
    dist = {}  # dictionary of final distances
    seen = {}
    # fringe is heapq with 4-tuples (distance,c,color,node)
    # use the count c to avoid comparing nodes (may not be able to)
    c = count()
    fringe = []
    for source in sources:
        seen[source] = 0
        push(fringe, (0, next(c), None, source))
    while fringe:
        (d, _, v_key, v) = pop(fringe)
        if (v, v_key) in dist:
            continue  # already searched this node.
        dist[(v, v_key)] = d
        if v == target:
            break
        for u, e_bunch in G_succ[v].items():
            for vu_key, e in e_bunch.items():
                if v_key == vu_key:
                    continue  # Require alternating keyed path
                cost = weight(v, u, e)
                if cost is None:
                    continue
                vu_dist = dist[(v, v_key)] + cost
                if cutoff is not None:
                    if vu_dist > cutoff:
                        continue
                if (u, vu_key) in dist:
                    u_dist = dist[(u, vu_key)]
                    if vu_dist < u_dist:
                        raise ValueError(
                            "Contradictory paths found:", "negative weights?"
                        )
                    elif pred is not None and vu_dist == u_dist:
                        pred[(u, vu_key)].append((v, v_key))
                elif (u, vu_key) not in seen or vu_dist < seen[(u, vu_key)]:
                    seen[(u, vu_key)] = vu_dist
                    push(fringe, (vu_dist, next(c), vu_key, u))
                    if paths is not None:
                        paths[(u, vu_key)] = paths[(v, v_key)] + [(u, vu_key)]
                    if pred is not None:
                        pred[(u, vu_key)] = [(v, v_key)]
                elif vu_dist == seen[(u, vu_key)]:
                    if pred is not None:
                        pred[(u, vu_key)].append((v, v_key))

    # The optional predecessor and path dictionaries can be accessed
    # by the caller via the pred and paths objects passed as arguments.
    return dist


class BreakpointGraph:
    def __init__(self, injson: Optional[str] = None, fai: Optional[str] = None) -> None:
        if not injson:
            self.G = nx.MultiDiGraph()
        else:
            with open(injson, "rt") as f:
                data = json.load(f)
                self.G = nx.cytoscape_graph(data)
        if fai:
            self.add_reference_from_file(fai)
        assert self.validate(), "Graph is invalid"

    @cached_property
    def chrom_ends(self) -> Dict[str, Tuple[str, str, int]]:
        "Return dictionary of {chromosome:(first_node,last_node,chromosome length)}"
        min_chr, max_chr = {}, {}
        for n_name, n_data in self.G.nodes(data=True):
            c = n_data["c"]
            p = n_data["p"]
            if p < min_chr.get(c, (inf, None))[0]:
                min_chr[c] = (p, n_name)
            if p > min_chr.get(c, (-1, None))[0]:
                max_chr[c] = (p, n_name)
        return {
            c: (min_chr[c][1], max_chr[c][1], (max_chr[c][0] - max_chr[c][0]))
            for c in max_chr
        }

    def add_reference_from_file(self, fname: str):
        for ref_line in open(fname, "rt"):
            ref_line = ref_line.strip()

            if len(ref_line) > 0:
                CHROM, length = ref_line.strip().split()[:2]
            self.add_reference(CHROM, int(length))

    def add_reference(self, chrom: str, length: int):
        start = Node(chrom, 1, True)
        end = Node(chrom, length, False)
        # start,end="start","end"
        self.add_node(start)
        self.add_node(end)

        self.add_seq(start, end)

    def add_node(self, node: Node) -> str:
        assert isinstance(node, Node), f"Expected Node, got {type(node)}"
        node_id = node_to_str(node)
        self.G.add_node(node_id, c=node.chrom, p=node.pos, is_pter=node.is_p_side)
        return node_id

    def add_edge(self, src: Node, tgt: Node, key: str, **kwargs):
        if isinstance(src, Node):
            src = node_to_str(src)
        if isinstance(tgt, Node):
            tgt = node_to_str(tgt)

        assert src != tgt, f"Self edge {src} -> {tgt}"
        self.G.add_edge(src, tgt, key, **kwargs)
        pass

    def add_seq(self, src: Node, tgt: Node, **kwargs):
        self.add_edge(src, tgt, key=EdgeType.SEQ.value, color="red", **kwargs)
        self.add_edge(tgt, src, key=EdgeType.SEQ.value, color="red", **kwargs)

    def add_ligation(self, src: Node, tgt: Node, **kwargs):
        log.info(f"Ligating {src} {tgt}")
        self.add_edge(src, tgt, key=EdgeType.LIG.value, **kwargs)

        pass

    def cytoscape_data(self) -> Dict:
        "Return the graph as dictionary suitable for cytoscape.js (after encoding as json)"
        json = nx.cytoscape_data(self.G)
        return json

    def find_seq_edge(self, chrom, pos) -> Tuple[Node, Node]:
        "Return the left and right nodes of the sequence edge covering position chrom:pos"
        for u, v, k in self.G.edges:
            if (
                k != EdgeType.SEQ.value
                or not self.G.nodes[u]["is_pter"]
                or self.G.nodes[v]["is_pter"]
            ):
                continue
            if (
                self.G.nodes[u]["c"] == self.G.nodes[v]["c"]
                and self.G.nodes[u]["c"] == chrom
                and self.G.nodes[u]["p"] <= pos <= self.G.nodes[v]["p"]
            ):
                if u == v:
                    pass
                return (u, v)
        raise ValueError(f"Could not find sequence edge for {chrom}:{pos}")

    def get_break_at(self, chrom: str, pos: int) -> Tuple[Node, Node]:
        "Return (and create if necessary) nodes on right side of chrom:pos and left side of chrom:pos+1"
        l_seq, r_seq = self.find_seq_edge(chrom, pos)
        assert l_seq != r_seq, "Troublesome  double node"
        assert self.G.nodes[l_seq]["is_pter"]
        assert not self.G.nodes[r_seq]["is_pter"]

        if self.G.nodes[r_seq]["p"] == pos:
            # Want to break after the last position of the segment
            # Find and return the pre-existing break
            for u, v, k, d in self.G.out_edges(r_seq, keys=True, data="variant"):
                if k != EdgeType.LIG.value or d != "ref":
                    continue
                assert u == r_seq
                return (u, v)
            # If we get here, r_seq is the end of the chromosome
            return (r_seq, None)

        # If inside the segment, create a new segment node
        new_l = self.add_node(Node(chrom, pos, False))
        self.add_seq(l_seq, new_l)

        # If inside the segment, create a new end segment node
        new_r = self.add_node(Node(chrom, pos + 1, True))
        self.add_seq(new_r, r_seq)

        assert not self.G.nodes[new_l]["is_pter"]
        assert self.G.nodes[new_r]["is_pter"]
        assert new_l != new_r
        self.G.remove_edge(l_seq, r_seq, EdgeType.SEQ.value)
        self.G.remove_edge(r_seq, l_seq, EdgeType.SEQ.value)

        self.add_ligation(new_l, new_r, variant="ref")
        # self.add_ligation(new_r, new_l, variant="ref")

        log.info(f"{new_l} {new_r}")

        # assert self.validate(), "Graph became invalid at break_at"
        return new_l, new_r

    def add_bnd(
        self,
        chrom: str,
        pos: int,
        is_left: bool,
        chrom2: str,
        pos2: int,
        is_left2: bool,
        variant_id: str,
    ):
        log.info(f"Adding BND: {chrom}:{pos} {is_left} {chrom2}:{pos2} {is_left2}")

        if not is_left:
            pos -= 1
        left, right = self.get_break_at(chrom, pos)
        lig1 = left if is_left else right

        if not is_left2:
            pos2 -= 1
        left2, right2 = self.get_break_at(chrom2, pos2)
        lig2 = left2 if is_left2 else right2
        self.add_ligation(lig1, lig2, variant=variant_id)
        # self.add_ligation(lig2, lig1, variant=variant_id)

        # assert self.validate(), "Graph became invalid at add_bnd"

    def to_graphviz(self, fname: str):
        ag = nx.nx_agraph.to_agraph(self.G)
        if fname.endswith(".dot"):
            ag.write(fname)
        else:
            if self.G.number_of_nodes() + self.G.number_of_edges() > 1000:
                prog = "sfdp"
            else:
                prog = "dot"
            ag.draw(fname, prog=prog)

    def validate(self) -> bool:
        # self.to_graphviz("dbg.png")
        # Each node is labelled with reference positionc
        for n, d in self.G.nodes(data=True):
            assert "p" in d, f"Node {n} is missing position"
            assert "c" in d, f"Node {n} is missing chromosome"

        # Each node has exactly one outgoing and one incoming seuqence edge
        for n in self.G.nodes():
            n_seq_edges = 0
            for u, v, k in self.G.edges(n, keys=True):
                if k == EdgeType.SEQ.value:
                    assert n_seq_edges < 2, f"Node {n} has multiple sequence edges"
                    n_seq_edges += 1

                    assert self.G.has_edge(
                        v, u, EdgeType.SEQ.value
                    ), f"Missing reverse edge {v}->{u}"

            assert (
                0 < n_seq_edges <= 2
            ), f"Node {n} has {n_seq_edges} outgoing sequence edge"

        # Each sequence position is covered by exactly one sequence edge
        tot_len = 0
        for u, v, k in self.G.edges(keys=True):
            if k != EdgeType.SEQ.value:
                continue
            assert (
                self.G.nodes[u]["c"] == self.G.nodes[v]["c"]
            ), f"Sequence edge {u}->{v} is between different chromosomes"

            assert set("pq") == set(
                [u[-1], v[-1]]
            ), f"invalid sequence edge {u} {v} {k}"
            assert self.G.has_edge(v, u), f"Missing reverse edge {v}->{u}"
            s_p, e_p = self.G.nodes[u]["p"], self.G.nodes[v]["p"]
            if s_p <= e_p:
                len = e_p - s_p + 1
                tot_len += len
            log.info(f"Sequence edge {u}->{v} is {len} long")

        if not hasattr(self, "ref_len"):
            self.ref_len = tot_len
        assert (
            True or self.ref_len <= tot_len
        ), f"Reference length mismatch: {self.ref_len} vs {tot_len}"
        self.ref_len = tot_len
        # Reference ligations are between adjacent reference positions
        for u, v, d in self.G.edges(data="variant"):
            if d != "ref":
                continue
            assert (
                abs(self.G.nodes[u]["p"] - self.G.nodes[v]["p"]) == 1
                and self.G.nodes[u]["c"] == self.G.nodes[v]["c"]
                and self.G.nodes[u]["is_pter"] != self.G.nodes[v]["is_pter"]
            ), f"Reference edge {u} -> {v} is not adjacent"

        es = [
            (u, v)
            for u, v, k, d in self.G.edges(keys=True, data=True)
            if k == EdgeType.SEQ.value or d.get("variant") == "ref"
        ]
        nc = nx.number_connected_components(nx.Graph(es))
        # if not hasattr(self, "number_of_components"):
        self.number_of_components = nc
        log.info(f"Number of components: {nc}")
        # assert (
        #    self.number_of_components <= nc
        # ), f"Reference graph has {nc} components, expected {self.number_of_components}"

        return True

    def add_inv(self, chrom: str, pos1: int, pos2: int, name: str):
        assert pos1 < pos2
        l1, r1 = self.get_break_at(chrom, pos1)
        l2, r2 = self.get_break_at(chrom, pos2 + 1)
        self.add_ligation(l1, l2, variant=name)
        self.add_ligation(r1, r2, variant=name)

        # assert self.validate(), "Graph became invalid at add_inv"

    def add_del(self, chrom: str, start: int, end: int, name: str):
        assert start < end
        l1, _ = self.get_break_at(chrom, start)
        _, r2 = self.get_break_at(chrom, end - 1)
        self.add_ligation(l1, r2, variant=name)
        # self.add_ligation(r2, l1, variant=name)
        # assert self.validate(), "Graph became invalid at add_del"

    def add_ins(self, chrom: str, pos: int, length: int, name: str):
        log.info(
            f"Ignoring insertion {name} at {chrom}:{pos} since it doesn't bring genomic locations closer"
        )
        pass

    def add_dup(self, chrom: str, start: int, end: int, name: str):
        log.info(
            f"Ignoring duplication {name} at {chrom}:{start}-{end} since it doesn't bring genomic locations closer"
        )
        pass

    def get_undirected(self) -> nx.MultiGraph:
        uG = self.G.to_undirected()
        nV = nx.number_of_edges(uG)
        for s, t, k, v in uG.edges(keys=True, data="variant"):
            et = EdgeType(k)
            # log.info(f"edge {s}->{t} key={k} variant={v}")
            if et == EdgeType.SEQ:
                length = abs(uG.nodes[t]["p"] - uG.nodes[s]["p"] + 1)

            elif et == EdgeType.LIG:
                length = 0.0 if v == "ref" else 1.0 / nV
            else:
                assert False, f"How on earth did you get here with edge {s}->{t} key={k} variant={v}"

            uG.edges[(s, t, k)]["length"] = length

        return uG

    def paths_from(self, chrom: str, pos: int, max_distance: int = 2000000) -> List:
        pter_node, _ = self.get_break_at(chrom, pos)

        uG = self.get_undirected()
        # uG = self.get_lengthed()
        log.info(f"Distances to {pter_node}")
        # Calculate shortest paths from pter_node to all nodes

        distance, predecessors, paths = dijkstra_single_alternating(
            uG, pter_node, max_distance, weight="length"
        )
        # Order to descending order of distance
        dist_descending = sorted(distance.items(), key=lambda x: x[1], reverse=True)

        worms = {}
        regions = []

        added = set()

        def _select_predecessor(node, cand_pred):
            pred_edge = None
            if len(cand_pred) == 0:
                pred = None
            else:
                # Take the reference ligation edge if possible
                pred = None

                for s, t, k, v in uG.edges(node, keys=True, data=True):
                    if t in cand_pred:
                        if pred is None or v.get("variant") == "ref":
                            pred = t
                            pred_edge = uG[s][t][k]

                    # log.info((s, t, k, v))

            return pred, pred_edge

        if True:
            apuG = self.G.copy()
            for n in apuG.edges:
                apuG.edges[n]["label"] = apuG.edges[n].get("variant", "seq")
            for n in apuG.nodes:
                apuG.nodes[n]["label"] = n + ":" + str(distance.get(n, -1))

            ag = nx.nx_agraph.to_agraph(apuG.subgraph(distance.keys()))
            ag.write("subgraph_directed.dot")

            apuG = uG.copy()
            for n in apuG.edges:
                apuG.edges[n]["label"] = (
                    apuG.edges[n].get("variant", "seq")
                    + ":"
                    + str(apuG.edges[n].get("length", "-1"))
                )
            for n in apuG.nodes:
                apuG.nodes[n]["label"] = n + ":" + str(distance.get(n, -1))
            ag = nx.nx_agraph.to_agraph(apuG.subgraph(distance.keys()))
            ag.write("subgraph_undirected.dot")

        seen_nodes = set()
        p = uG.nodes[pter_node]["p"]
        report_regions = {
            "refp": [
                (
                    uG.nodes[pter_node]["c"],
                    max(0, p - max_distance),
                    p,
                    "ref:tail",
                    max_distance,
                )
            ]
        }
        for node, node_dist in dist_descending:
            if node in seen_nodes:
                continue

            regions = []
            node_dist = floor(node_dist)

            path = paths[node]

            region_name = []
            for point_idx in reversed(range(len(path))):
                if point_idx == 0:
                    continue
                point_node, point_key = path[point_idx]
                seen_nodes.add(point_node)
                point_key = EdgeType(point_key) if point_key is not None else None
                point_data = uG.nodes[point_node]

                source_node = path[point_idx - 1][0]
                source_data = uG.nodes[source_node]
                e_data = uG[point_node][source_node][point_key.value]
                e_name = (
                    e_data["variant"]
                    if "variant" in e_data
                    else f"{point_data['c']}:{point_data['p']}->{source_data['c']}:{source_data['p']}"
                )
                region_name.append(e_name)
            region_name = ":".join(region_name)

            for point_idx in reversed(range(len(path))):
                if point_idx == 0:
                    continue
                point_node, point_key = path[point_idx]
                seen_nodes.add(point_node)
                point_key = EdgeType(point_key) if point_key is not None else None
                point_data = uG.nodes[point_node]

                source_node = path[point_idx - 1][0]
                source_data = uG.nodes[source_node]
                e_data = uG[point_node][source_node][point_key.value]

                if point_idx == (len(path) - 1):
                    # If we came to to this node with LIG link, we can extend further with the SEQ one
                    if point_key == EdgeType.LIG:
                        remain_dist = max_distance - node_dist
                        other_end = (
                            point_data["p"]
                            + (1 if point_data["is_pter"] else -1) * remain_dist
                        )
                        if point_data["is_pter"]:
                            other_end = point_data["p"] + remain_dist
                        else:
                            other_end = point_data["p"] - remain_dist

                        s_pos, e_pos = list(sorted([point_data["p"], other_end]))
                        r_chrom = point_data["c"]
                        r_name = e_data["variant"] + ":tail"
                        regions.append((r_chrom, s_pos, e_pos, r_name, max_distance))
                    else:
                        remain_dist = max_distance - distance[point_node]
                        if point_data["is_pter"]:
                            s_pos, e_pos = (
                                max(0, point_data["p"] - remain_dist),
                                source_data["p"],
                            )
                        else:
                            s_pos, e_pos = (
                                source_data["p"],
                                min(
                                    point_data["p"] + remain_dist,
                                    self.chrom_ends[point_data["c"]][2],
                                ),
                            )
                        s_pos, e_pos = list(sorted([point_data["p"], source_data["p"]]))
                        r_chrom = point_data["c"]
                        r_name = f"{e_data['length']}bpDangle"

                        assert s_pos <= e_pos
                        regions.append(
                            (r_chrom, s_pos, e_pos, r_name, distance[point_node])
                        )
                        log.info(
                            f"Dangling end {point_node}:{point_key} dist {distance[point_node]} on {region_name} {str(path)} "
                        )
                        break

                        # assert False,f"Probably should be here with {point_node}:{point_key} on {str(path)}"
                elif point_idx > 0:
                    source_node = path[point_idx - 1][0]
                    source_data = uG.nodes[source_node]
                    e_data = uG[point_node][source_node][point_key.value]
                    log.info(e_data)
                    if point_key == EdgeType.SEQ:
                        assert (
                            source_data["c"] == point_data["c"]
                        ), f"Bad SEQ edge {point_node} {source_node} {e_data}"

                        s_pos, e_pos = list(sorted([point_data["p"], source_data["p"]]))
                        r_chrom = point_data["c"]
                        r_name = f"{e_data['length']}bp"
                        regions.append(
                            (r_chrom, s_pos, e_pos, r_name, distance[point_node])
                        )
                    elif point_key == EdgeType.LIG:
                        r = regions.pop()
                        new_r = tuple(
                            list(r[:3]) + [r[3] + ":" + e_data["variant"]] + list(r[4:])
                        )
                        log.info(f"{r} to {new_r}")
                        regions.append(new_r)
                    else:
                        log.warning(
                            f"Why here  with {point_node}:{point_key} - {source_node} on {str(path)}"
                        )
            if len(regions) > 0:
                report_regions[region_name] = regions
            log.info(f"Starting from {node}")

            # while distance[node] > 0:
            #     seen_nodes.add(node)
            #     pred = predecessors[node][0]
            #     pred_edge_type, pred_edge = min(
            #         uG[node][pred].items(), key=lambda x: x[1]["length"]
            #     )

            #     if (
            #         pred_edge_type == EdgeType.LIG.value
            #         and pred_edge.get("variant") != "ref"
            #     ):
            #         region_name.append(pred_edge["variant"])
            #     elif pred_edge_type == EdgeType.SEQ.value:
            #         start, end = list(
            #             sorted([uG.nodes[node]["p"], uG.nodes[pred]["p"]])
            #         )
            #         regions.append((uG.nodes[node]["c"], start, end))

            #     log.info(
            #         f"{node}:{node_dist}->{pred}:{distance[pred]} {pred_edge_type} {pred_edge} (towards {pter_node}) "
            #     )
            #     node = pred
            # region_name = ":".join(region_name)
            # report_regions.extend(list(r) + [region_name] for r in regions)

        log.info(report_regions)
        return report_regions

        for node, node_dist in dist_descending:
            node_dist = floor(
                node_dist
            )  # Clean away the fractional distances used to optimize away the SV:s
            assert uG.has_edge(node, predecessors[node][0])
            if node in added:
                continue
            else:
                added.add(node)
            pred, pred_edge = _select_predecessor(node, predecessors[node])
            if pred is None:
                continue

            nData = uG.nodes[node]
            pData = uG.nodes[pred]

            # The furthest node to this direction.
            if pred_edge["key"] == EdgeType.SEQ.value:
                # If the edge leading to the most remote node was sequence, we are at the end of the chromosome
                s_pos, e_pos = list(sorted([nData["p"], pData["p"]]))
                assert nData["c"] == pData["c"]
                r = nData["c"], s_pos, e_pos, node_dist
            else:
                # We are next to an unused SEQ edge that we can use to get to the max_distance limit
                end_node, edge_data = [
                    (t, d)
                    for s, t, k, d in uG.edges(node, data=True, keys=True)
                    if k == EdgeType.SEQ.value
                ].pop()
                eData = uG.nodes[end_node]
                dist_remain = max_distance - floor(node_dist)
                assert dist_remain < edge_data["length"]
                if eData["p"] > nData["p"]:
                    s_pos, e_pos = nData["p"], nData["p"] + dist_remain
                else:
                    s_pos, e_pos = nData["p"] - dist_remain, nData["p"]
                r = nData["c"], s_pos, e_pos, node_dist + dist_remain
            regions.append(r)

            log.info(
                f"Got extra {dist_remain}bp from node {node} which is {node_dist} away from {pter_node}. {str(r)}"
            )
            log.info(f"Predecessor is {pred} {str(pred_edge)}")
            # Trace the back to the source position
            while pred is not None:
                node = pred
                if node in added:
                    break  # Quit, if we've aready seen this node
                else:
                    added.add(node)

                pred, pred_edge = _select_predecessor(node, predecessors[node])
                log.info(f"Next predecessor is {pred} {str(pred_edge)}")
                if pred is None:
                    break  # Quit if we're at the origin node

                nData = uG.nodes[node]
                pData = uG.nodes[pred]

                if pred_edge["key"] == EdgeType.SEQ.value:
                    # Report sequence edges as is
                    s_pos, e_pos = list(sorted([nData["p"], pData["p"]]))
                    assert nData["c"] == pData["c"]
                    r = nData["c"], s_pos, e_pos, node_dist
                    regions.append(r)
                else:  # Ligation edge
                    if pred_edge["variant"] == "ref":
                        pass
                    else:
                        sv_name = pred_edge["variant"]
                        r = f"{pred}-{node}:{sv_name}"
                        regions.append(r)

        # for end_node, path in s_paths.items():
        #     cur_chrom = uG[pter_node]["c"]
        #     cur_pos = uG[pter_node]["p"]
        #     # Length of path up to now
        #     up_to_length = 0
        #     for si in range(len(path) - 1):
        #         s = path[si]
        #         t = path[si + 1]
        #         edge = uG[s][t]
        #         assert len(edge) == 1, (s, t, str(edge))

        #         if EdgeType.SEQ.value in edge:
        #             up_to_length += edge[EdgeType.SEQ.value]["length"]

        #             if cur_chrom == uG[s]["c"] and cur_pos == (uG[s]["p"] - 1):
        #                 cur_pos = uG[s]["p"]
        #                 log.info()

        #             region = (uG[s]["c"], uG[s]["p"], uG[t]["p"], up_to_length)

        #             regions.setdefault(pter_node, list()).append(region)
        #         elif EdgeType.LIG.value in edge:
        #             lig_edge = edge[EdgeType.LIG.value]

        #             if lig_edge["variant"] == "ref":
        #                 pass
        #             else:
        #                 sv = (
        #                     uG[s]["c"],
        #                     uG[s]["p"],
        #                     uG[t]["c"],
        #                     uG[t]["p"],
        #                     lig_edge["variant"],
        #                 )
        #                 worms.setdefault(pter_node, list()).append(sv)

        #         else:
        #             assert False
        #         pass

        # pass
        # # import matplotlib.pyplot as plt
        # # nx.draw_spring(uG)
        # # plt.savefig("spring.pdf")
        return regions

    def style(self) -> Dict:
        # the stylesheet for the graph
        style = [
            {
                "selector": "node",
                "style": {"background-color": "#666", "label": "data(id)"},
            },
            {
                "selector": "edge",
                "style": {
                    "width": 3,
                    "line-color": "#ff0000",
                    #'target-arrow-color': '#ccc',
                    # target-arrow-shape': 'triangle',
                    #'curve-style': 'bezier'
                },
            },
        ]
        return style
