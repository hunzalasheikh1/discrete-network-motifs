# Finding Network Motifs in an Email Network

CS1005 Discrete Structures, Fall 2026 course project. Implements the network
motif method of Milo et al. (2002) on the SNAP `email-Eu-core` dataset and
compares the triad profiles of two departments.

## Group

| Member | Roll number | Section |
|--------|-------------|---------|
| Hunzala Sheikh | 21i-1779 | CS-A |

This project was done individually, so R is this one roll number.

## Parameters

| Parameter | Formula | Value |
|-----------|---------|-------|
| R | sum of last 4 digits of roll numbers | **1779** |
| Pair number | R mod 190 | 69 → (i, j) = (3, 19) |
| Department A | top20[3] | department **21** (61 nodes, 601 edges) |
| Department B | top20[19] | department **20** (14 nodes, 70 edges) |
| Random networks | 20 + (R mod 31) | **32** |
| Swap attempts per network | (5 + (R mod 6)) × edges | 8 × edges (A: 4808, B: 560) |
| Random seed | R | 1779 |

Two choices the statement leaves open:

- "Number of edges" in the swap-attempt formula is the number of edges of the
  department subgraph being randomized.
- The seed is R. Random network number r (r = 0 … 31) uses seed R + r, so the
  run is fully reproducible from R but the 32 networks are different from each
  other (using the same seed 32 times would give 32 identical graphs and σ = 0).

Top-20 departments by internal edges (after cleaning), index 0 → 19:

`14, 4, 7, 21, 1, 10, 17, 0, 15, 11, 19, 13, 16, 36, 5, 9, 8, 22, 37, 20`

## How to run

Needs Python 3 and matplotlib (only used for the chart).

```
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python main.py
```

The dataset is in `data/`. To download it again:

```
cd data
curl -LO https://snap.stanford.edu/data/email-Eu-core.txt.gz
curl -LO https://snap.stanford.edu/data/email-Eu-core-department-labels.txt.gz
gunzip -kf *.gz
```

`main.py` prints the deliverables of T1–T6 and writes `results/zscores_R1779.png`
(T7) and `results/results_R1779.csv`. The roll numbers are the `ROLL_NUMBERS`
list at the top of `main.py`; they can also be given on the command line
(`python main.py 1779`).

`verify.py` (optional, needs networkx) compares our T4 counts with
`nx.triadic_census`. networkx is used only for this check. Its 16 triad types
are in a different order, so each type is translated to our class by running
our own `triad_class` on its template graph. Both departments match exactly.

## Files

| File | Contents |
|------|----------|
| `main.py` | All tasks T1–T7: cleaning, top-20, `triad_class`, census, `randomize`, Z-scores, chart |
| `verify.py` | Optional cross-check of T4 against networkx |
| `data/` | SNAP edge list and department labels |
| `results/` | Chart and results table for R = 1779 |

## Method

**Cleaning (T1).** 25,571 lines → 24,929 edges after removing self-loops and
duplicates. 1,005 nodes, 42 departments.

**triad_class (T3).** For an ordering (x0, x1, x2) the triad is a 6-bit number,
bit k set when the k-th of 0→1, 0→2, 1→0, 1→2, 2→0, 2→1 is an edge. The
canonical code is the minimum over all 6 orderings; the 13 connected canonical
codes 3, 6, 7, 10, 11, 15, 21, 23, 25, 27, 30, 31, 63 are classes 1–13.

Hand example, the directed cycle a→b, b→c, c→a:

| Ordering (x0, x1, x2) | Edges present | Bits 5…0 | Code |
|---|---|---|---|
| (a, b, c) | 0→1, 1→2, 2→0 | 011001 | 25 |
| (a, c, b) | 0→2, 2→1, 1→0 | 100110 | 38 |
| (b, a, c) | 1→0, 0→2, 2→1 | 100110 | 38 |
| (b, c, a) | 2→0, 0→1, 1→2 | 011001 | 25 |
| (c, a, b) | 1→2, 2→0, 0→1 | 011001 | 25 |
| (c, b, a) | 2→1, 1→0, 0→2 | 100110 | 38 |

Minimum = 25 → **Class 9**. The program prints the same table.

**Census (T4).** Every connected triad has a node adjacent to the other two, so
for each node we go through all pairs of its (undirected) neighbours. A triangle
is found from all three of its nodes, so each sorted triple is put in a set and
classified only the first time it is seen.

**randomize (T5).** Pick edges (a, b) and (c, d) uniformly at random and replace
them with (a, d) and (c, b). Reject if a = d, c = b, or (a, d) or (c, b) already
exists; rejected attempts still count. After the swaps the function asserts
that the graph is still simple and that every in- and out-degree is unchanged.
The swap keeps degrees because a and c still each send one edge and b and d
still each receive one.

**Z-scores (T6).** Z = (N_real − μ) / σ with the population standard deviation
over the 32 random networks, Z = 0 if σ = 0. Motif if Z > 2, anti-motif if
Z < −2.

## Results (R = 1779)

### T4: triad counts

| Class | Code | Dept A (21) | Dept B (20) |
|------:|-----:|------------:|------------:|
| 1 | 3 | 126 | 2 |
| 2 | 6 | 113 | 2 |
| 3 | 7 | 908 | 23 |
| 4 | 10 | 44 | 0 |
| 5 | 11 | 19 | 0 |
| 6 | 15 | 174 | 1 |
| 7 | 21 | 420 | 16 |
| 8 | 23 | 919 | 24 |
| 9 | 25 | 0 | 0 |
| 10 | 27 | 30 | 1 |
| 11 | 30 | 41 | 0 |
| 12 | 31 | 423 | 14 |
| 13 | 63 | 985 | 48 |

### T6: Z-scores

| Class | Code | Z (Dept A, 21) | Result A | Z (Dept B, 20) | Result B |
|------:|-----:|---------------:|----------|---------------:|----------|
| 1 | 3 | −9.21 | anti-motif | −0.41 | – |
| 2 | 6 | −11.71 | anti-motif | −1.95 | – |
| 3 | 7 | −1.78 | – | −1.79 | – |
| 4 | 10 | −7.82 | anti-motif | −1.26 | – |
| 5 | 11 | −5.73 | anti-motif | −0.58 | – |
| 6 | 15 | −4.56 | anti-motif | −0.89 | – |
| 7 | 21 | −4.36 | anti-motif | −1.29 | – |
| 8 | 23 | 13.51 | motif | 1.98 | – |
| 9 | 25 | −3.90 | anti-motif | −0.26 | – |
| 10 | 27 | −13.50 | anti-motif | −1.66 | – |
| 11 | 30 | −8.15 | anti-motif | −1.48 | – |
| 12 | 31 | −10.48 | anti-motif | −1.61 | – |
| 13 | 63 | 12.45 | motif | 2.17 | motif |

Means and standard deviations are in `results/results_R1779.csv`.

### T7: chart

![Z-scores](results/zscores_R1779.png)

### T8: how do the two departments communicate differently?

Department 21 (61 people, 601 edges) has a strongly non-random structure: 11 of
the 13 classes are significant. Its two motifs are class 8 (one person with
two-way email to two others who do not email each other, Z = 13.5) and class 13
(three people who all email each other both ways, Z = 12.5), and every class
that contains a one-way edge, except class 3, is an anti-motif (for example
class 10, Z = −13.5, and class 2, the chain a→b→c, Z = −11.7). So in department
21 email is reciprocal far more often than its degrees alone would produce:
people talk in two-way pairs and in tight fully mutual groups, and one-way
"broadcast" or relay patterns are rare. Department 20 (14 people, 70 edges)
shows the same direction in every class, but only class 13 crosses the
threshold (Z = 2.17), with class 8 just under it (Z = 1.98); nothing is an
anti-motif. Department 20 is small and dense, so its degree sequence already
forces most of its structure: only 1.7% of swap attempts were accepted, against
7.5% in department 21, so the random graphs stay close to the real one and the
real counts are not far from the random means. The difference is therefore that
department 21's reciprocal, clustered communication is a real organizing
pattern beyond what degrees explain, while department 20 is one small group in
which almost everyone emails almost everyone, and that is mostly explained by
its degrees.

## Contributions

| Member | Work |
|--------|------|
| Hunzala Sheikh (21i-1779) | Everything: data download and cleaning, top-20 list and parameters (T1), induced subgraphs (T2), `triad_class` and the hand example (T3), triad census (T4), `randomize` and the degree check (T5), Z-scores (T6), chart (T7), analysis (T8), networkx cross-check, README and video. |

## Reference

Milo, R., Shen-Orr, S., Itzkovitz, S., Kashtan, N., Chklovskii, D., & Alon, U.
(2002). Network Motifs: Simple Building Blocks of Complex Networks. *Science*,
298(5594), 824–827.
