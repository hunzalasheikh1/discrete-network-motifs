# =============================================================================
# CS1005 Discrete Structures - Fall 2026 - Course Project
# Finding Network Motifs in an Email Network (Milo et al., 2002)
#
# GROUP PARAMETERS (all derived from ROLL_NUMBERS below, see Section 5)
#   R                    = sum of the last 4 digits of every member's roll no.
#   Pair number          = R mod 190  -> (i, j) -> Dept A = top20[i], Dept B = top20[j]
#   Random networks      = 20 + (R mod 31)
#   Swap attempts        = (5 + (R mod 6)) x (number of edges of the subgraph)
#   Random seed          = R
#
# With ROLL_NUMBERS = [1779]:
#   R = 1779
#   Pair number 69 -> (3, 19) -> Department A = 21, Department B = 20
#   Random networks = 32
#   Swap attempts   = 8 x edges  (A: 8 x 601 = 4808, B: 8 x 70 = 560)
#   Random seed     = 1779  (random network r uses seed R + r)
# The same values are recomputed and printed by Task 1 on every run.
#
# Run:   python main.py
# =============================================================================

import csv
import os
import random
import sys
from itertools import permutations

# Last 4 digits of every group member's roll number (e.g. 25i-1234 -> 1234).
ROLL_NUMBERS = [1779]

HERE = os.path.dirname(os.path.abspath(__file__))
EDGE_FILE = os.path.join(HERE, "data", "email-Eu-core.txt")
LABEL_FILE = os.path.join(HERE, "data", "email-Eu-core-department-labels.txt")
RESULT_DIR = os.path.join(HERE, "results")

# The 13 connected canonical codes, sorted ascending -> Class 1 .. Class 13.
CANONICAL_CODES = [3, 6, 7, 10, 11, 15, 21, 23, 25, 27, 30, 31, 63]
CODE_TO_CLASS = {code: k + 1 for k, code in enumerate(CANONICAL_CODES)}

# Bit k of a configuration is 1 when the k-th ordered pair below is an edge.
# Positions refer to an ordering (x0, x1, x2) of the three nodes.
BIT_EDGES = [(0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)]


# ----------------------------------------------------------------------------
# T1: load + clean data, top-20 list, parameters
# ----------------------------------------------------------------------------
def load_edges(path):
    """Read 'u v' lines, drop self-loops and duplicate edges -> simple digraph."""
    edges = set()
    with open(path) as f:
        for line in f:
            parts = line.split()
            if len(parts) != 2:
                continue
            u, v = int(parts[0]), int(parts[1])
            if u != v:              # remove self-loops
                edges.add((u, v))   # a set removes duplicates
    return edges


def load_departments(path):
    """Read 'node department' lines -> dict node -> department."""
    dept = {}
    with open(path) as f:
        for line in f:
            parts = line.split()
            if len(parts) == 2:
                dept[int(parts[0])] = int(parts[1])
    return dept


def top20_departments(edges, dept):
    """Rank departments by internal edges (largest first, ties -> smaller ID)."""
    internal = {d: 0 for d in set(dept.values())}
    for u, v in edges:
        if dept[u] == dept[v]:
            internal[dept[u]] += 1
    ranked = sorted(internal, key=lambda d: (-internal[d], d))
    return ranked[:20], internal


def pair_from_number(p):
    """The p-th pair (i, j), 0 <= i < j <= 19, in lexicographic order."""
    count = 0
    for i in range(20):
        for j in range(i + 1, 20):
            if count == p:
                return i, j
            count += 1
    raise ValueError("pair number must be in 0..189")


# ----------------------------------------------------------------------------
# T2: induced subgraph of one department
# ----------------------------------------------------------------------------
def induced_subgraph(edges, dept, d):
    """Nodes of department d and the edges with BOTH endpoints in d."""
    nodes = sorted(n for n in dept if dept[n] == d)
    members = set(nodes)
    sub = sorted((u, v) for u, v in edges if u in members and v in members)
    return nodes, sub


# ----------------------------------------------------------------------------
# T3: triad classification through the canonical code
# ----------------------------------------------------------------------------
def configuration_code(order, edge_set):
    """6-bit integer of the triad for one fixed ordering (x0, x1, x2)."""
    code = 0
    for bit, (p, q) in enumerate(BIT_EDGES):
        if (order[p], order[q]) in edge_set:
            code |= 1 << bit
    return code


def canonical_code(a, b, c, edge_set):
    """Minimum configuration code over all 3! = 6 orderings of {a, b, c}."""
    return min(configuration_code(order, edge_set)
               for order in permutations((a, b, c)))


def triad_class(a, b, c, edge_set):
    """Class 1..13 of the triad {a, b, c}; 0 if the triad is not connected."""
    return CODE_TO_CLASS.get(canonical_code(a, b, c, edge_set), 0)


def hand_example():
    """Print one small example in full so it can be checked by hand."""
    edge_set = {("a", "b"), ("b", "c"), ("c", "a")}   # directed 3-cycle
    print("Hand example: edges a->b, b->c, c->a")
    print("  ordering (x0,x1,x2)   bits 543210   code")
    for order in permutations(("a", "b", "c")):
        code = configuration_code(order, edge_set)
        print("  (%s, %s, %s)             %s       %2d"
              % (order[0], order[1], order[2], format(code, "06b"), code))
    code = canonical_code("a", "b", "c", edge_set)
    k = triad_class("a", "b", "c", edge_set)
    print("  canonical code = minimum = %d  ->  Class %d" % (code, k))
    assert (code, k) == (25, 9)


# ----------------------------------------------------------------------------
# T4: triad census
# ----------------------------------------------------------------------------
def triad_census(edges):
    """Return [N1..N13]: number of connected 3-subsets of each class.

    Every connected triad has a 'centre' adjacent to the other two, so we only
    look at pairs of neighbours of each node. A triangle is reached from all
    three of its nodes, so the sorted triple is stored in a set to count it once.
    """
    edge_set = set(edges)
    neighbours = {}                      # undirected neighbourhoods
    for u, v in edge_set:
        neighbours.setdefault(u, set()).add(v)
        neighbours.setdefault(v, set()).add(u)

    seen = set()
    counts = [0] * 13
    for centre, nbrs in neighbours.items():
        nbrs = sorted(nbrs)
        for x in range(len(nbrs)):
            for y in range(x + 1, len(nbrs)):
                triple = tuple(sorted((centre, nbrs[x], nbrs[y])))
                if triple in seen:
                    continue
                seen.add(triple)
                k = triad_class(triple[0], triple[1], triple[2], edge_set)
                counts[k - 1] += 1
    return counts


# ----------------------------------------------------------------------------
# T5: null model - double-edge swaps
# ----------------------------------------------------------------------------
def degree_sequences(edges):
    """(out-degree dict, in-degree dict) of an edge list."""
    out_deg, in_deg = {}, {}
    for u, v in edges:
        out_deg[u] = out_deg.get(u, 0) + 1
        in_deg[v] = in_deg.get(v, 0) + 1
    return out_deg, in_deg


def randomize(edges, attempts, seed):
    """Random simple digraph with the same in/out degrees as `edges`.

    One attempt: pick edges (a, b) and (c, d) uniformly at random and replace
    them by (a, d) and (c, b). The attempt is rejected (graph unchanged) if it
    would create a self-loop (a == d or c == b) or a parallel edge
    ((a, d) or (c, b) already present). Rejected attempts still count.
    """
    rng = random.Random(seed)
    edge_list = list(edges)          # always start from the original graph
    edge_set = set(edge_list)
    m = len(edge_list)
    accepted = 0
    if m >= 2:
        for _ in range(attempts):
            i = rng.randrange(m)
            j = rng.randrange(m)
            a, b = edge_list[i]
            c, d = edge_list[j]
            if a == d or c == b or (a, d) in edge_set or (c, b) in edge_set:
                continue             # rejected, graph unchanged
            edge_set.remove((a, b))
            edge_set.remove((c, d))
            edge_set.add((a, d))
            edge_set.add((c, b))
            edge_list[i] = (a, d)
            edge_list[j] = (c, b)
            accepted += 1

    # Checks: still simple, same number of edges, every degree unchanged.
    assert len(edge_set) == m == len(edge_list)
    assert all(u != v for u, v in edge_list)
    assert degree_sequences(edge_list) == degree_sequences(edges), \
        "in/out-degree sequence changed"
    return edge_list, accepted


# ----------------------------------------------------------------------------
# T6: Z-scores
# ----------------------------------------------------------------------------
def z_scores(real_counts, random_counts):
    """Z_k = (N_k(G) - mean_k) / std_k (population std); Z_k = 0 if std_k = 0."""
    n = len(random_counts)
    means, stds, zs = [], [], []
    for k in range(13):
        values = [counts[k] for counts in random_counts]
        mean = sum(values) / n
        variance = sum((x - mean) ** 2 for x in values) / n   # population
        std = variance ** 0.5
        z = (real_counts[k] - mean) / std if std > 0 else 0.0
        means.append(mean)
        stds.append(std)
        zs.append(z)
    return means, stds, zs


def analyse_department(sub_edges, n_random, attempts, seed):
    """Census of the real subgraph, census of each random graph, Z-scores."""
    real = triad_census(sub_edges)
    random_counts = []
    total_accepted = 0
    for r in range(n_random):
        # Seed R + r: reproducible from R, but every random network differs.
        rand_edges, accepted = randomize(sub_edges, attempts, seed + r)
        total_accepted += accepted
        random_counts.append(triad_census(rand_edges))
    means, stds, zs = z_scores(real, random_counts)
    accept_rate = total_accepted / (n_random * attempts) if attempts else 0.0
    return real, means, stds, zs, accept_rate


# ----------------------------------------------------------------------------
# T7: grouped bar chart
# ----------------------------------------------------------------------------
def plot_z_scores(z_a, z_b, dept_a, dept_b, R, n_random, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    classes = list(range(1, 14))
    width = 0.4
    fig, ax = plt.subplots(figsize=(11, 5.5))
    ax.bar([k - width / 2 for k in classes], z_a, width,
           label="Department A (dept %d)" % dept_a, color="#1f77b4")
    ax.bar([k + width / 2 for k in classes], z_b, width,
           label="Department B (dept %d)" % dept_b, color="#ff7f0e")
    ax.axhline(2, color="black", linestyle="--", linewidth=1)
    ax.axhline(-2, color="black", linestyle="--", linewidth=1, label="Z = ±2")
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_xticks(classes)
    ax.set_xticklabels(["%d\n(%d)" % (k, CANONICAL_CODES[k - 1]) for k in classes])
    ax.set_xlabel("Triad class (canonical code)")
    ax.set_ylabel("Z-score")
    ax.set_title("Triad Z-scores, departments %d vs %d  |  R = %d, %d random networks"
                 % (dept_a, dept_b, R, n_random))
    ax.legend()
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ----------------------------------------------------------------------------
# Output helpers
# ----------------------------------------------------------------------------
def verdict(z):
    return "motif" if z > 2 else ("anti-motif" if z < -2 else "-")


def print_table(title, header, rows):
    print("\n" + title)
    print("  " + "".join(h.rjust(w) for h, w in header))
    for row in rows:
        print("  " + "".join(str(cell).rjust(w) for cell, (_, w) in zip(row, header)))


def main():
    rolls = [int(x) for x in sys.argv[1:]] or ROLL_NUMBERS

    # ---- T1 ----------------------------------------------------------------
    edges = load_edges(EDGE_FILE)
    dept = load_departments(LABEL_FILE)
    top20, internal = top20_departments(edges, dept)

    R = sum(rolls)
    pair_number = R % 190
    i, j = pair_from_number(pair_number)
    dept_a, dept_b = top20[i], top20[j]
    n_random = 20 + (R % 31)
    multiplier = 5 + (R % 6)

    print("=" * 70)
    print("T1  Data and parameters")
    print("=" * 70)
    print("Nodes: %d   Edges after cleaning: %d   Departments: %d"
          % (len(dept), len(edges), len(set(dept.values()))))
    print_table("Top-20 departments by internal edges",
                [("index", 7), ("dept", 7), ("internal edges", 16)],
                [(n, d, internal[d]) for n, d in enumerate(top20)])
    print("\nRoll numbers (last 4 digits): %s" % rolls)
    print("R                     = %d" % R)
    print("Pair number           = R mod 190 = %d  ->  (i, j) = (%d, %d)" % (pair_number, i, j))
    print("Department A          = top20[%d] = department %d" % (i, dept_a))
    print("Department B          = top20[%d] = department %d" % (j, dept_b))
    print("Random networks       = 20 + (R mod 31) = %d" % n_random)
    print("Swap attempts         = (5 + (R mod 6)) x edges = %d x edges" % multiplier)
    print("Random seed           = %d" % R)

    # ---- T2 ----------------------------------------------------------------
    print("\n" + "=" * 70)
    print("T2  Induced subgraphs")
    print("=" * 70)
    nodes_a, edges_a = induced_subgraph(edges, dept, dept_a)
    nodes_b, edges_b = induced_subgraph(edges, dept, dept_b)
    for name, d, nodes, sub in (("A", dept_a, nodes_a, edges_a),
                                ("B", dept_b, nodes_b, edges_b)):
        print("Department %s (dept %d): %d nodes, %d edges, swap attempts = %d"
              % (name, d, len(nodes), len(sub), multiplier * len(sub)))
        print("  nodes: %s" % nodes)

    # ---- T3 ----------------------------------------------------------------
    print("\n" + "=" * 70)
    print("T3  triad_class")
    print("=" * 70)
    hand_example()

    # ---- T4, T5, T6 ----------------------------------------------------------
    print("\n" + "=" * 70)
    print("T4-T6  Census, null model, Z-scores")
    print("=" * 70)
    res_a = analyse_department(edges_a, n_random, multiplier * len(edges_a), R)
    res_b = analyse_department(edges_b, n_random, multiplier * len(edges_b), R)
    print("T5 check passed: in/out-degrees unchanged in all %d random networks "
          "(accepted swaps: A %.1f%%, B %.1f%%)"
          % (2 * n_random, 100 * res_a[4], 100 * res_b[4]))

    print_table("T4  Triad counts in the real subgraphs",
                [("class", 6), ("code", 6), ("N(A)", 9), ("N(B)", 9)],
                [(k + 1, CANONICAL_CODES[k], res_a[0][k], res_b[0][k]) for k in range(13)])

    for name, d, res in (("A", dept_a, res_a), ("B", dept_b, res_b)):
        real, means, stds, zs, _ = res
        print_table("T6  Department %s (dept %d)" % (name, d),
                    [("class", 6), ("N real", 9), ("mean", 11), ("std", 10),
                     ("Z", 10), ("result", 12)],
                    [(k + 1, real[k], "%.2f" % means[k], "%.2f" % stds[k],
                      "%.2f" % zs[k], verdict(zs[k])) for k in range(13)])

    # ---- save results --------------------------------------------------------
    os.makedirs(RESULT_DIR, exist_ok=True)
    csv_path = os.path.join(RESULT_DIR, "results_R%d.csv" % R)
    with open(csv_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["class", "code",
                    "N_A", "mean_A", "std_A", "Z_A", "result_A",
                    "N_B", "mean_B", "std_B", "Z_B", "result_B"])
        for k in range(13):
            row = [k + 1, CANONICAL_CODES[k]]
            for real, means, stds, zs, _ in (res_a, res_b):
                row += [real[k], "%.4f" % means[k], "%.4f" % stds[k],
                        "%.4f" % zs[k], verdict(zs[k])]
            w.writerow(row)

    # ---- T7 ----------------------------------------------------------------
    fig_path = os.path.join(RESULT_DIR, "zscores_R%d.png" % R)
    plot_z_scores(res_a[3], res_b[3], dept_a, dept_b, R, n_random, fig_path)
    print("\nT7  Chart saved to %s" % fig_path)
    print("    Table saved to %s" % csv_path)


if __name__ == "__main__":
    main()
