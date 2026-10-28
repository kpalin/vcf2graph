import json
import sys 

try:
    import pygraphviz
    import networkx as nx
except ImportError as e :
    print("Either pygraphviz or networkx is missing. Please install those before trying again {e}",file=sys.stderr)
    sys.exit(1)

from networkx.drawing.nx_agraph import graphviz_layout
from networkx.drawing.nx_agraph import to_agraph

with open(sys.argv[1]) if len(sys.argv)==2 else sys.stdin as f:
    graph = json.load(f)



nodes = graph["elements"]["nodes"]
edges = graph["elements"]["edges"]

G = nx.MultiDiGraph()

for node in nodes:
    G.add_node(node["data"]["id"])

for edge in edges:
    G.add_edge(
        edge["data"]["source"],
        edge["data"]["target"]
    )

# Convert to Graphviz
A = to_agraph(G)
A.graph_attr.update(
    rankdir="LR",
    nodesep="0.5",
    ranksep="1.0"
)

# All pter nodes at p=1 share the same rank
pter_nodes = [
    node["data"]["id"]
    for node in nodes
    if node["data"].get("is_pter") is True
    and node["data"].get("p") == 1
]

if pter_nodes:
    A.add_subgraph(pter_nodes, name="pter_rank", rank="same")

# Compute layout
A.layout(prog="dot")

# Write coordinates back to Cytoscape JSON
for node in nodes:
    x, y = map(float, A.get_node(node["data"]["id"]).attr["pos"].split(","))
    node["position"] = {"x": x, "y": -y}

#with open("output.json", "w") as f:
f=sys.stdout    
json.dump(graph, f, indent=2)