from enum import Enum
import json
from typing import Dict, Optional
import logging as log
import networkx as nx

from collections import namedtuple

Node = namedtuple("Node", ("chrom", "pos"))


def node_to_str(node: Node) -> str:
    return f"{node.chrom}:{node.pos}"


class BreakpointGraph:
    def __init__(self, injson: Optional[str] = None, fai: Optional[str] = None) -> None:
        if not injson:
            self.G = nx.DiGraph()
        else:
            with open(injson, "rt") as f:
                data = json.load(f)
                self.G = nx.cytoscape_graph(data)
        if fai:
            self.add_reference_from_file(fai)

    def add_reference_from_file(self, fname: str):
        for ref_line in open(fname, "rt"):
            ref_line = ref_line.strip()

            if len(ref_line) > 0:
                CHROM, length, _ = ref_line.strip().split("\t", 2)
            self.add_reference(CHROM, int(length))

    def add_reference(self, chrom: str, end: int):
        start = Node(chrom, 1)
        end = Node(chrom, end)
        # start,end="start","end"
        self.add_node(start)
        self.add_node(end)
        self.add_edge(start, end, variant="ref")

    def add_node(self, node: Node):
        self.G.add_node(node_to_str(node), c=node.chrom, p=node.pos)

    def add_edge(self, src: Node, tgt: Node, **kwargs):
        self.G.add_edge(node_to_str(src), node_to_str(tgt), **kwargs)

    def cytoscape_data(self) -> Dict:
        json = nx.cytoscape_data(self.G)
        return json

    def get_break_at(self, chrom: str, pos: int):
        pass

    def add_bnd(
        self,
        chrom: str,
        pos: int,
        is_left: bool,
        chrom2: str,
        pos2: int,
        is_left2: bool,
    ):
        log.info(f"Adding BND: {chrom}:{pos} {is_left} {chrom2}:{pos2} {is_left2}")
        left, right = self.get_break_at(chrom, pos)
        left2, right2 = self.get_break_at(chrom2, pos2)

    # node = Node(chrom, pos)
    # self.G.add_node(node)
    # self.G.add_edge(str(node), str(node), variant="bnd")

    def add_inv(self, chrom: str, ps: int):
        pass

    def add_del(self, chrom: str, start: int, end: int):
        pass

    def add_ins(self, chrom: str, pos: int, name: str, length: int):
        pass

    def add_dup(self, chrom: str, start: int, end: int):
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
