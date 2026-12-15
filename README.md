# z7k4q

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/YTXOXTY/vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/YTXOXTY/vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected
graphs with up to 40 vertices, in pure Python 3.13 (standard library
only). `main.py` reads the batch from the only file in `/input`
(`<id>.in`) and writes one integer per line to `/output/<id>.out`;
with no `/input` it falls back to stdin/stdout for the sample check.
Repeated edges are harmless (adjacency is a bitmask OR).

## Method

Adjacency is one Python int bitmask per vertex throughout. Each graph
is split into connected components by a level BFS that simultaneously
builds the bipartition sides and detects odd cycles, then per
component (a complete component answers k-1 immediately):

- **Bipartite** — König's theorem: the answer is the size of a maximum
  matching, found by a greedy pre-pass that matches every left vertex
  with a free neighbour, then Kuhn augmenting paths only for the rest.
- **Denser** (average degree ≥ 4) — α(G) = ω(complement), solved by a
  BBMC-style maximum-clique branch and bound on the complement. The
  greedy colouring bound (a clique cover of G) is built with bigint
  operations, keeping each colour class as a bitmask and popping
  classes off the end as the bound tightens. The incumbent
  is a greedy independent set (ascending degree), improved by
  (1,2)-swap local search on larger, sparser components.
- **Sparser** — independent-set branching on a maximum-degree vertex
  (take it or drop it) with degree ≤ 1 reductions, degree-2 folding,
  component splitting inside the recursion, and memoisation.

Parsing avoids `int()` per token: tokens are mapped through a
precomputed dict in a C `map` loop, and edges are consumed pairwise
with `zip`/`islice`, which measured ~18% faster than `map(int, ...)`
on dense batches (parsing dominates there).

## Variant comparison

Benchmarked on generated batches mimicking the hidden-test families
(random regular, medium/dense/sparse random, bipartite + trees,
symmetric (circulant/Paley/Kneser/Petersen), planted/crown, traps,
small; 541 graphs total). CPU time, best of 5–7 runs, solver only:

| variant | total CPU |
|---|---:|
| MIS branching, max-degree + degree ≤ 1 (reference-style) | 675 ms |
| Tomita max clique on complement, list colouring | 1053 ms |
| VC branch v vs N(v), matching bound | ~8.3 s (wall) |
| BBMC bitset colouring only | 329 ms |
| Hybrid: components + König + BBMC/MIS by density | 205 ms |
| + BBMC micro-optimisations | 199 ms |
| + degree-2 folding / split / memo in sparse solver | 197 ms |
| Threshold avg-degree 6 instead of 4 | 254 ms (rejected) |
| BBMC with degree-order relabelling | 366 ms (rejected) |
| Merged BFS, array matching, gated local search | 192 ms |
| + greedy matching pre-pass, complete shortcut, mask colour classes | **163 ms** |

Correctness: all three public examples match byte-identically across
two runs; verified against brute force on all 32,768 graphs on 6
vertices plus 3,000 random graphs up to 14 vertices, and against the
reference-style solver on all generated batches.
