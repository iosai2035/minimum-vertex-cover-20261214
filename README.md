# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/iosai2035/minimum-vertex-cover-20261214/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/iosai2035/minimum-vertex-cover-20261214/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of small graphs (up to 64 graphs,
up to 40 vertices each), in pure Python 3 standard library.

## Run

The program reads the single batch file `/input/<id>.in` and writes one
answer per graph (the exact minimum vertex cover size, plain decimal) to
`/output/<id>.out`:

```sh
python3 -P -s main.py
```

If `/input` contains no `.in` file it falls back to reading the batch
from stdin and writing answers to stdout.

Input format: first line `T`, then per graph a line `N M` followed by
`M` lines `u v` (undirected edges; duplicates are allowed and count
once; vertex labels may be 0-based or 1-based).

Sample input:

```text
3
5 5
0 1
1 2
2 3
3 4
4 0
4 6
0 1
0 2
0 3
1 2
1 3
2 3
4 3
0 1
1 2
2 3
```

Sample output:

```text
3
3
2
```

## Algorithm

The solver computes a maximum independent set and uses
`tau(G) = |V| - alpha(G)`. Vertices are bits of Python integers, so
neighbourhood operations are single bigint AND/OR operations. Each
connected component is handled separately:

- **Bipartite components** (including forests) are solved in polynomial
  time by König's theorem: `alpha = |V| - nu`, where `nu` is the size of
  a maximum matching (Kuhn's augmenting-path algorithm).
- **Other components** use branch-and-bound:
  - lower bound: a min-degree greedy maximal independent set;
  - upper bound: a greedy clique cover (an independent set contains at
    most one vertex from each clique), recomputed in the search only
    when the remaining slack is small enough for it to prune;
  - reduction: a vertex of degree at most 1 is taken immediately (some
    maximum independent set contains it);
  - branching: on a maximum-degree vertex among the lowest set bit and
    its neighbours — include it (removing its closed neighbourhood) or
    exclude it. This local choice keeps each search node cheap while
    branching on a high-degree vertex.

Duplicate edges collapse naturally in the adjacency bitmasks. The
program is deterministic, uses no network, and needs no third-party
packages.

## Verification

The solver was checked against brute force on every graph with at most
6 vertices, every 7-vertex graph with at most 6 or at least 15 edges,
and thousands of random graphs up to 16 vertices (0-based and 1-based
labels, with and without duplicate edges), plus structured cases with
known answers: empty and complete graphs on 40 vertices (0 and 39),
path/cycle/star on 40 vertices (20/20/1), the Petersen graph (6),
`K20,20` (20), disjoint triangles and disjoint cliques. On simulated
64-graph batches resembling the hidden tests (random regular, sparse,
medium/dense random, bipartite/forest, multipartite, planted-cover and
circulant graphs, all at 40 vertices) a full batch takes roughly
5–125 ms locally beyond interpreter start-up, the slowest being sparse
random-regular batches.

## Complexity

Bipartite components cost `O(V * E)`. The branch-and-bound is exact and
exponential in the worst case, but with `N <= 40` the bounds above keep
the search tiny in practice: dense graphs are closed by the clique-cover
bound, sparse graphs by the leaf reduction and branching, and
disconnected graphs by component decomposition.
