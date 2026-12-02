# Optional cross-check of the T4 counts.
# networkx is used ONLY here, to check our own triad census (allowed by the
# project rules). nx.triadic_census uses 16 named types in a different order,
# so each networkx type is first translated to our Class 1..13 by classifying
# its template graph with our own triad_class.
#
# Run:   python verify.py            (same roll-number arguments as main.py)

import sys

import networkx as nx

import main as m

rolls = [int(x) for x in sys.argv[1:]] or m.ROLL_NUMBERS
R = sum(rolls)
edges = m.load_edges(m.EDGE_FILE)
dept = m.load_departments(m.LABEL_FILE)
top20, _ = m.top20_departments(edges, dept)
i, j = m.pair_from_number(R % 190)

# networkx type name -> our class (0 = not connected)
name_to_class = {}
for name in nx.algorithms.triads.TRIAD_NAMES:
    g = nx.triad_graph(name)
    a, b, c = list(g.nodes())
    name_to_class[name] = m.triad_class(a, b, c, set(g.edges()))

for label, d in (("A", top20[i]), ("B", top20[j])):
    nodes, sub = m.induced_subgraph(edges, dept, d)
    ours = m.triad_census(sub)
    g = nx.DiGraph()
    g.add_nodes_from(nodes)
    g.add_edges_from(sub)
    theirs = [0] * 13
    for name, count in nx.triadic_census(g).items():
        k = name_to_class[name]
        if k:
            theirs[k - 1] += count
    print("Department %s (dept %d)" % (label, d))
    print("  ours     :", ours)
    print("  networkx :", theirs)
    assert ours == theirs, "census mismatch"
    print("  match")
