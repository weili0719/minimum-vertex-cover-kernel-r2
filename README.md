# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/weili0719/minimum-vertex-cover-kernel-r2/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/weili0719/minimum-vertex-cover-kernel-r2/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)


Exact minimum vertex cover sizes for a batch of undirected graphs
(up to 64 graphs, up to 40 vertices each), in pure Python with integer
bitmasks. The program reads the batch file in `/input` and writes one
answer per graph to `/output`.

## Method

The cover size is `n - alpha`, where `alpha` is the size of a maximum
independent set. Each connected component takes the cheapest exact route
that applies:

- **Bipartite components** are solved by Koenig's theorem: a greedy
  matching completed by augmenting paths gives the maximum matching, and
  `alpha = |V| - matching`.
- **Leaf and universal-vertex reductions** shrink reducible components
  (a leaf is always taken into the independent set; a universal vertex
  never needs to be), re-splitting the component after each reduction.
- **Remaining cores** use a Tomita-style branch-and-bound for a maximum
  clique of the complement graph, bounded by a greedy clique cover
  (a colouring of the complement). Vertices are ordered first by a greedy
  clique-cover order on regular cores and by complement degeneracy order
  otherwise; a greedy minimum-degree independent set seeds the bound.

Duplicate edges, isolated vertices, empty graphs and disconnected graphs
are all handled. Output is deterministic: two runs write identical bytes.

## Run

```sh
python3 -P -s main.py   # reads /input/<id>.in, writes /output/<id>.out
```

Input format: line 1 is `T`; each graph is a line `N M` followed by `M`
edge lines `u v`. Output: one integer per graph, in input order.

## Verification

Checked against brute force on hundreds of small random graphs, against
the public examples (brief, edge cases and the practice batch of random
regular graphs), and on synthetic batches mirroring the hidden families:
bipartite graphs, forests, dense and medium-density random graphs, random
regular graphs, planted covers, crowns, circulant graphs, complete
multipartite graphs, disjoint odd cycles, wheels and complements of
sparse graphs. Two runs on the same input write byte-identical output.

## License

MIT — see `LICENSE`.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
