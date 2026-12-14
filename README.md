# Minimum Vertex Cover Solver

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/refaiahmad199-lgtm/vertex-cover-solver/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/refaiahmad199-lgtm/vertex-cover-solver/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for graphs up to N = 40, built for least
CPU: bitmask branch-and-bound (branch on a maximum-degree vertex) with
exact kernelisation (isolated vertices, leaf forcing, triangle
forcing), connected-component decomposition, memoisation on the active
vertex mask, maximal-matching and clique-cover lower bounds, and
greedy upper bounds.

Reads `/input/<id>.in` and writes `/output/<id>.out`; with no input
files it reads stdin and writes stdout. Input: `T`, then per graph
`N M` followed by `M` edges `u v` (0- or 1-based). Output: the exact
minimum vertex cover size per graph, one integer per line.

## Run

```sh
python3 main.py
```
