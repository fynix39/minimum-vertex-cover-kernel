# Minimum Vertex Cover — Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/fynix39/minimum-vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/fynix39/minimum-vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of small graphs (up to 64 graphs,
up to 40 vertices each), written for the make.fun bounty
[Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).
Among entries that answer every hidden test correctly, the least CPU time
wins, so the program is built around integer-bitmask adjacency and
kernel-style reductions rather than generality.

## How it runs

`main.py` (Python 3.13, standard library only) reads the single batch file
from the input directory (`MAKEFUN_INPUT_DIR`, falling back to `/input`)
and writes one integer per graph — the size of a minimum vertex cover —
to the matching file in the output directory (`MAKEFUN_OUTPUT_DIR`,
falling back to `/output`).

Input format: first line `T`, then per graph a line `N M` followed by `M`
edge lines `u v`. Edges are undirected and may be listed more than once,
in either order; duplicates collapse in the bitmask adjacency.

## Algorithm

Per connected component:

- **Bipartite component** — König's theorem: the cover size equals the
  maximum matching size (greedy seed plus augmenting paths). A tree is
  settled by the reductions below instead.
- **Otherwise** — cover = |V| − α, where α (maximum independent set) is
  found by branch-and-bound:
  - isolated and leaf vertices are taken into the independent set;
  - degree-2 vertices are folded into a single merged vertex (or taken
    outright when they sit in a triangle);
  - a greedy incumbent and a clique-cover upper bound prune the search;
  - branching picks a maximum-degree vertex (take it, or drop it).
  - Small or very dense components skip the bound, where plain
    branch-and-reduce is faster.

## Verification

- All three public examples (brief, edge cases, practice) match exactly.
- Fuzzed against brute-force subset enumeration / an independent exact
  oracle on 7,012 random graphs (N ≤ 22, all densities, duplicated and
  reversed edges, plus N=1, M=0 and a twice-listed K40): no mismatches.
- Ten synthetic 64-graph batches mimicking the disclosed hidden-test
  classes (bipartite/forest, dense, format/small, medium, planted,
  regular, sparse, symmetric, traps, mixed) all match an exact reference
  solver, at about 1.4× less CPU than a plain maximum-independent-set
  branch-and-reduce baseline (1.41× on the practice test).
- Output is deterministic: repeated runs are byte-identical.

## License

MIT — see [LICENSE](LICENSE).
