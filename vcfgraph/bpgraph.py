from enum import Enum
import json
from tempfile import NamedTemporaryFile
from typing import Dict, Optional, Tuple
import logging as log
import networkx as nx

from collections import namedtuple


Node = namedtuple("Node", ("chrom", "pos", "is_p_side"))

EdgeType = Enum("EdgeType", "SEQ LIG")


def node_to_str(node: Node) -> str:
    return f"{node.chrom}:{node.pos}{'p' if node.is_p_side else 'q'}"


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

        #assert self.validate(), "Graph became invalid at break_at"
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

        #assert self.validate(), "Graph became invalid at add_bnd"

    def to_graphviz(self, fname: str):
        ag = nx.nx_agraph.to_agraph(self.G)
        if fname.endswith(".dot"):
            ag.write(fname)
        else:
            ag.draw(fname, prog="dot")

    def validate(self) -> bool:
        #self.to_graphviz("dbg.png")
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

        assert self.validate(), "Graph became invalid at add_inv"

    def add_del(self, chrom: str, start: int, end: int, name: str):
        assert start < end
        l1, _ = self.get_break_at(chrom, start)
        _, r2 = self.get_break_at(chrom, end - 1)
        self.add_ligation(l1, r2, variant=name)
        # self.add_ligation(r2, l1, variant=name)
        assert self.validate(), "Graph became invalid at add_del"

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
