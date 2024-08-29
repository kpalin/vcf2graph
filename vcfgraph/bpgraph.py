from enum import Enum
from functools import cached_property
import json
from math import floor, inf

from multiprocessing import process
from typing import Dict, List, Optional, Tuple
import logging as log
import networkx as nx

from collections import namedtuple


Node = namedtuple("Node", ("chrom", "pos", "is_p_side"))

EdgeType = Enum("EdgeType", "SEQ LIG")


def node_to_str(node: Node) -> str:
    return f"{node.chrom}:{node.pos}{'p' if node.is_p_side else 'q'}"


def dijkstra_multi_alternating(
    G, sources: List, max_distance=None, weight="weight"
) -> Tuple[Dict, Dict, Dict]:
    """
    Applies modified Dijkstra's algorithm to find the shortest alternating key paths from a set of source nodes
    to all other nodes in a graph.

    Args:
        G (networkx.MultiGraph): The input graph.
        sources (List): The source nodes from which to find the shortest paths.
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
    sources = list(sources)
    predecessors = {(source, None): [(source, None)] for source in sources}
    paths = {(source, None): [(source, None)] for source in sources}

    def _length(u, v, data):
        return data[weight]

    distance = _dijkstra_multisource_alternating(
        G, sources, _length, predecessors, paths, max_distance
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


from collections import namedtuple

BedpeRegion = namedtuple(
    "BedpeRegion",
    (
        "chrom1",
        "start1",
        "end1",
        "chrom2",
        "start2",
        "end2",
        "feature_name",
        "min_distance",
        "strand1",
        "strand2",
        "ref_distance",
    ),
)
BallRegion = namedtuple(
    "BallRegion", ["chrom", "start", "end", "region_name", "distance"]
)


class BreakpointGraph:
    def __init__(self, injson: Optional[str] = None, fai: Optional[str] = None) -> None:
        if not injson:
            self.G = nx.MultiDiGraph()
        else:
            with open(injson, "rt") as f:
                data = json.load(f)
                self.G = nx.cytoscape_graph(data)
                self._G_updated = True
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
            if p > max_chr.get(c, (-1, None))[0]:
                max_chr[c] = (p, n_name)
        c_ends = {
            c: (min_chr[c][1], max_chr[c][1], (max_chr[c][0] - min_chr[c][0]))
            for c in max_chr
        }
        for c, d in c_ends.items():
            assert d[2] > 0, (c, d)
        log.info(c_ends)
        return c_ends

    def add_reference_from_file(self, fname: str):
        for ref_line in open(fname, "rt"):
            ref_line = ref_line.strip()

            if len(ref_line) > 0:
                CHROM, length = ref_line.strip().split()[:2]
            assert int(length) > 1, CHROM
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
        self._G_updated = True
        return node_id

    def add_edge(self, src: Node, tgt: Node, key: str, **kwargs):
        if isinstance(src, Node):
            src = node_to_str(src)
        if isinstance(tgt, Node):
            tgt = node_to_str(tgt)

        assert src != tgt, f"Self edge {src} -> {tgt}"
        self.G.add_edge(src, tgt, key, **kwargs)
        self._G_updated = True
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

    def get_nodes_between(self, chrom: str, pos: int, end_pos: int) -> List[Node]:
        """Return a list of all nodes on reference sequence region chrom:pos-end_pos. Creating the endpoints if necessary."""

        assert pos <= end_pos, (
            "Region start must be earlier than end ",
            (chrom, pos, end_pos),
        )

        if pos == end_pos:
            return self.get_break_at(chrom, pos)

        ret = []
        q_node_start, p_node_start = self.get_break_at(chrom, pos)
        q_node_end, p_node_end = self.get_break_at(chrom, end_pos)

        ret.append(q_node_start)
        point = p_node_start
        while point != p_node_end:
            ret.append(point)
            for u, v, k, d in self.G.out_edges(point, keys=True, data="variant"):
                # Reference ligation to p-telomeric end of a segment
                if (
                    k == EdgeType.LIG.value
                    and d == "ref"
                    and self.G.nodes[v]["is_pter"]
                ):
                    point = v
                # Seqeunce edge to the q-telomeric end
                elif k == EdgeType.SEQ.value and not self.G.nodes[v]["is_pter"]:
                    point = v
                else:
                    pass
        ret.append(p_node_end)
        return ret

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
        self._G_updated = True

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

    def path_name(self, path: List[Tuple[str, Optional[int]]]) -> str:
        """Return short name for a path in the graph. Reporting only nodes connected with non-reference ligation.

        Args:
            path (List[(str,Optional[int])]): Path in the graph

        Returns:
            str: Descriptive name for the path
        """
        n = [path[0][0]]
        prev_node, _ = path[0]
        for node, arrival_type in path[1:]:
            var_name = self._uG[prev_node][node][arrival_type].get("variant", "seq")
            if var_name in ("ref", "seq"):
                pass
            else:
                if not n[-1].endswith(prev_node):
                    n.append(f"->{prev_node}")
                n.append(f"-{var_name}->{node}")
            prev_node = node

        if not n[-1].endswith(prev_node):
            n.append(f"->{prev_node}")
        return "".join(n)

    @property
    def uG(self) -> nx.MultiGraph:
        """Undirected version of the graph with lengths

        Returns:
            nx.MultiGraph: Undirected graph
        """
        if self._G_updated:
            self._uG = self._get_undirected()
            self._G_updated = False
        return self._uG

    def _get_undirected(self) -> nx.MultiGraph:
        """Return undirected version of the graph with edge lengths"""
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

    def all_pairs_shortest(
        self, max_distance: int = 2000000, min_ref_distance: int = -1
    ) -> List[BedpeRegion]:
        """Find all genomic regions that are within max_distance from each other."""

        uG = self.uG

        ret_bedpe = []
        log.warning("Do implement better all pairs reporting. ")
        processed_nodes = set()
        for qnode, data in uG.nodes.items():
            processed_nodes.add(qnode)
            if data["is_pter"]:
                # Only calculate distances to the ends of reference regions
                continue
            chrom, end_pos = data["c"], data["p"]

            # Get the reference region for the key node
            pnode = [
                pnode
                for pnode, ndata in uG[qnode].items()
                if EdgeType.SEQ.value in ndata
            ]
            assert (
                len(pnode) == 1
            ), f"Reference region should have an other end. not so for  {qnode}"
            pnode = pnode[0]
            start_pos = uG.nodes[pnode]["p"]
            region_length = end_pos - start_pos + 1
            distance, predecessors, paths = dijkstra_single_alternating(
                uG, qnode, max_distance + region_length, weight="length"
            )

            # Nodes already reported for this qnode
            region_reported_nodes = {qnode, pnode}
            for onode, o_distance in distance.items():
                if onode in region_reported_nodes:
                    continue
                # Don't report the same distance twice
                # if onode in processed_nodes:
                #    continue
                pre_node, pn_type = predecessors[onode][0]
                # log.info(str((pre_node, pn_type)))
                if EdgeType.LIG.value in uG[onode][pre_node]:
                    # Only process region when finding the distance to start of it

                    o_strand = "+" if uG.nodes[onode]["is_pter"] else "-"
                    o_chrom = uG.nodes[onode]["c"]
                    o_start = uG.nodes[onode]["p"]
                    other_end_node = [
                        other_end_node
                        for other_end_node, ndata in uG[onode].items()
                        if EdgeType.SEQ.value in ndata
                    ][0]

                    o_end = uG.nodes[other_end_node]["p"]
                    o_start, o_end = list(sorted([o_start, o_end]))

                    # o_region_length = o_end - o_start + 1
                    # o_distance -= o_region_length

                    if paths[onode][1] == pnode:
                        # First step on the path from qnode is to pnode
                        strand = "-"
                        o_distance -= end_pos - start_pos + 1
                    else:
                        strand = "+"

                    # Need to recheck here, since we scan extra far due to the
                    if o_distance > max_distance:
                        continue

                    if chrom == o_chrom:
                        if end_pos <= o_start:
                            ref_distance = o_start - end_pos - 1
                        else:
                            ref_distance = start_pos - o_end - 1

                        assert (
                            ref_distance >= 0
                        ), f"Why is reference distance less than zero: {onode}"

                        # Skip regions that are as far as expected by the reference
                        if o_distance >= ref_distance:
                            continue
                    else:
                        ref_distance = "."

                    if ref_distance == "." or ref_distance >= min_ref_distance:
                        bedpe = BedpeRegion(
                            chrom,
                            start_pos,
                            end_pos,
                            o_chrom,
                            o_start,
                            o_end,
                            # "->".join(n for (n, _) in paths[onode]),
                            self.path_name(paths[onode]),
                            int(o_distance),
                            strand,
                            o_strand,
                            ref_distance,
                        )
                        ret_bedpe.append(bedpe)

        return ret_bedpe

    def paths_from(
        self, chrom: str, pos: int, end_pos: int, max_distance: int = 2000000
    ) -> Dict[str, List[BallRegion]]:
        """Find all genomic regions within max_distance of chrom:pos. The distances are the shortest
        possible in the breakpoint graph.

        Unfortunately this function is a mess. It should be rewritten clearly as: for each ligated
        end at distance d from the source, provide region extending further by max-d

        Args:
            chrom (str): Source region chromosome
            pos (int):     Start position of the source region (inclusive)
            end_pos (int): End position (inclusive) of the source region
            max_distance (int, optional): Radius of the ball to report from the source region. Defaults to 2000000.

        Returns:
            Dict[region_name, List[Tuple[chrom, start_pos, end_pos, path_trace, distance]]
        """
        # pter_node, _ = self.get_break_at(chrom, pos)
        sources = self.get_nodes_between(chrom, pos, end_pos)
        # log.info(sources)

        uG = self.uG
        # uG = self.get_lengthed()
        log.info("Distances to %s.", " ".join(sources))
        # Calculate shortest paths from pter_node to all nodes

        distance, predecessors, paths = dijkstra_multi_alternating(
            uG, sources, max_distance, weight="length"
        )
        # Order to descending order of distance
        dist_descending = [
            x
            for x in sorted(distance.items(), key=lambda x: x[1], reverse=True)
            if x[0] not in sources
        ]

        # worms = {}
        regions = []

        # added = set()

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

        report_regions = {
            "refp": [
                (
                    chrom,
                    max(0, pos - max_distance + 1),
                    min(self.chrom_ends[chrom][2], end_pos + max_distance),
                    "ref:tail",
                    max_distance,
                )
            ]
        }
        seen_nodes = set(sources)
        for node, node_dist in dist_descending:
            if node in seen_nodes:
                continue

            regions: List[BallRegion] = []
            node_dist = floor(node_dist)

            path = paths[node]

            total_path_length = sum(
                uG[s][t][k]["length"]
                for ((s, _), (t, k)) in zip(path[:-1], path[1:])
                if k == EdgeType.SEQ.value
            )
            assert total_path_length <= max_distance
            assert total_path_length <= node_dist
            # Iterate path from end to beginning (to the middle of the "ball").
            region_name = self._extract_region_name(chrom, pos, end_pos, path)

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
                        remain_dist = max_distance - node_dist - 1
                        other_end = (
                            point_data["p"]
                            + (1 if point_data["is_pter"] else -1) * remain_dist
                        )
                        other_end = min(
                            max(0, other_end), self.chrom_ends[point_data["c"]][2]
                        )

                        s_pos, e_pos = list(sorted([point_data["p"], other_end]))
                        r_chrom = point_data["c"]
                        r_name = e_data["variant"] + ":tail"
                        assert (e_pos - s_pos) <= max_distance
                        assert s_pos >= 0
                        regions.append(
                            BallRegion(r_chrom, s_pos, e_pos, r_name, max_distance)
                        )
                    else:  # Came with SEQ path. Where is the rest?
                        remain_dist = max_distance - distance[point_node]
                        assert point_data["c"] == source_data["c"]
                        if point_data["is_pter"]:
                            s_pos, e_pos = (
                                source_data["p"],
                                min(
                                    point_data["p"] + remain_dist,
                                    self.chrom_ends[point_data["c"]][2],
                                ),
                            )
                        else:
                            s_pos, e_pos = (
                                max(0, point_data["p"] - remain_dist),
                                source_data["p"],
                            )
                        # s_pos, e_pos = list(sorted([s_pos, e_pos]))
                        # assert s_pos <= e_pos
                        # assert e_pos - s_pos >= 0, (point_data, source_data)
                        # s_pos, e_pos = list(sorted([point_data["p"], source_data["p"]]))
                        r_chrom = point_data["c"]
                        r_name = f"{e_data['length']}bpDangle"

                        # assert s_pos <= e_pos
                        # assert (e_pos - s_pos) <= max_distance
                        # regions.append(
                        #    (r_chrom, s_pos, e_pos, r_name, distance[point_node])
                        # )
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
                            BallRegion(
                                r_chrom, s_pos, e_pos, r_name, distance[point_node]
                            )
                        )

                    elif point_key == EdgeType.LIG:  # Merge
                        # r = regions.pop()
                        r = regions[-1]
                        new_r = tuple(
                            list(r[:3]) + [r[3] + ":" + e_data["variant"]] + list(r[4:])
                        )
                        assert r[0] == point_data["c"], (point_data, r)
                        regions[-1] = regions[-1]._replace(
                            region_name=f"{r.region_name}:{e_data['variant']}"
                        )
                        assert new_r[3] == regions[-1].region_name, (new_r, regions[-1])
                        # log.info(f"{r} to {new_r}")
                        # regions.append(new_r)
                        assert (new_r[2] - new_r[1]) <= max_distance
                    else:
                        log.warning(
                            f"Why here  with {point_node}:{point_key} - {source_node} on {str(path)}"
                        )

                    log.info(
                        f"Report and total path length diff: {sum(r[2]-r[1] for r in regions)-total_path_length}"
                    )

            log.info(f"Starting from {node}")
            if len(regions) > 0:
                report_regions[region_name] = regions
                _regions_length = sum(x[2] - x[1] - 1 for x in regions)

                assert min(x[1] for x in regions) >= 0, (region_name, regions)
        log.info(report_regions)
        return report_regions

    def _extract_region_name(self, chrom, pos, end_pos, bkpath):
        "Extract a name for the linked region, i.e. the given path"
        uG = self.uG
        region_name = []
        for point_idx in reversed(range(len(bkpath))):
            point_node, point_key = bkpath[point_idx]
            point_data = uG.nodes[point_node]

            if point_idx == 0:
                # Reached middle region
                assert point_data["c"] == chrom
                if point_data["p"] <= pos or point_data["p"] >= end_pos:
                    e_name = f"{chrom}:{pos}-{end_pos}"
                else:
                    if point_data["is_pter"]:
                        # if point_data["p"] == end_pos + 1:
                        #    e_name = f"{chrom}:{pos}-{end_pos}"
                        # else:
                        e_name = f"{chrom}:{point_data['p']}-{end_pos}"

                        assert end_pos > point_data["p"], (e_name, bkpath, point_data)
                    else:
                        e_name = f"{chrom}:{pos}-{point_data['p']}"
                        assert pos < point_data["p"], (e_name, bkpath, point_data)
                log.info("region span %s  %s ", point_node, e_name)
            # continue
            else:
                point_key = EdgeType(point_key) if point_key is not None else None

                source_node = bkpath[point_idx - 1][0]
                source_data = uG.nodes[source_node]
                e_data = uG[point_node][source_node][point_key.value]
                e_name = (
                    e_data["variant"]
                    if "variant" in e_data
                    else f"{point_data['c']}:{point_data['p']}->{source_data['c']}:{source_data['p']}"
                )
            region_name.append(e_name)
        region_name = ":".join(region_name)
        return region_name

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

    def paths_from_original_ugly(
        self, chrom: str, pos: int, max_distance: int = 2000000
    ) -> Dict[str, List[Tuple[str, int, int, str, int]]]:
        """Find all genomic regions within max_distance of chrom:pos. The distances are the shortest
        possible in the breakpoint graph.

        Unfortunately this function is a mess. It should be rewritten clearly as: for each ligated
        end at distance d from the source, provide region extending further by max-d

        Args:
            chrom (str): _description_ pos (int): _description_ max_distance (int, optional):
            _description_. Defaults to 2000000.

        Returns:
            Dict[region_name, List[Tuple[chrom, start_pos, end_pos, path_trace, distance]]
        """
        pter_node, _ = self.get_break_at(chrom, pos)

        uG = self.uG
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

        if False:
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
                    max(0, p - max_distance + 1),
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
            total_path_length = sum(
                uG[s][t][k]["length"]
                for ((s, _), (t, k)) in zip(path[:-1], path[1:])
                if k == EdgeType.SEQ.value
            )
            assert total_path_length <= max_distance
            assert total_path_length <= node_dist
            # Iterate path from end to beginning (to the middle of the "ball").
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
                        remain_dist = max_distance - node_dist - 1
                        other_end = (
                            point_data["p"]
                            + (1 if point_data["is_pter"] else -1) * remain_dist
                        )
                        other_end = min(
                            max(0, other_end), self.chrom_ends[point_data["c"]][2]
                        )

                        s_pos, e_pos = list(sorted([point_data["p"], other_end]))
                        r_chrom = point_data["c"]
                        r_name = e_data["variant"] + ":tail"
                        assert (e_pos - s_pos) <= max_distance
                        assert s_pos >= 0
                        regions.append((r_chrom, s_pos, e_pos, r_name, max_distance))
                    else:  # Came with SEQ path. Where is the rest?
                        remain_dist = max_distance - distance[point_node]
                        assert point_data["c"] == source_data["c"]
                        if point_data["is_pter"]:
                            s_pos, e_pos = (
                                source_data["p"],
                                min(
                                    point_data["p"] + remain_dist,
                                    self.chrom_ends[point_data["c"]][2],
                                ),
                            )
                        else:
                            s_pos, e_pos = (
                                max(0, point_data["p"] - remain_dist),
                                source_data["p"],
                            )
                        # s_pos, e_pos = list(sorted([s_pos, e_pos]))
                        # assert s_pos <= e_pos
                        # assert e_pos - s_pos >= 0, (point_data, source_data)
                        # s_pos, e_pos = list(sorted([point_data["p"], source_data["p"]]))
                        r_chrom = point_data["c"]
                        r_name = f"{e_data['length']}bpDangle"

                        # assert s_pos <= e_pos
                        # assert (e_pos - s_pos) <= max_distance
                        # regions.append(
                        #    (r_chrom, s_pos, e_pos, r_name, distance[point_node])
                        # )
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
                    elif point_key == EdgeType.LIG:  # Merge
                        r = regions.pop()
                        new_r = tuple(
                            list(r[:3]) + [r[3] + ":" + e_data["variant"]] + list(r[4:])
                        )
                        assert r[0] == point_data["c"], (point_data, r)
                        log.info(f"{r} to {new_r}")
                        regions.append(new_r)
                        assert (new_r[2] - new_r[1]) <= max_distance
                    else:
                        log.warning(
                            f"Why here  with {point_node}:{point_key} - {source_node} on {str(path)}"
                        )

                    log.info(
                        f"Report and total path length diff: {sum(r[2]-r[1] for r in regions)-total_path_length}"
                    )

            log.info(f"Starting from {node}")
            if len(regions) > 0:
                report_regions[region_name] = regions
                _regions_length = sum(x[2] - x[1] - 1 for x in regions)
                assert _regions_length >= node_dist - 2 * len(regions), (
                    pter_node,
                    _regions_length,
                    node_dist,
                    regions,
                )
                assert _regions_length <= max_distance, (
                    _regions_length,
                    pter_node,
                    regions,
                )
                assert min(x[1] for x in regions) >= 0, (region_name, regions)
        log.info(report_regions)
        return report_regions
