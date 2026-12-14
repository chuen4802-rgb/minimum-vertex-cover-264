# minimum-vertex-cover-264

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/chuen4802-rgb/minimum-vertex-cover-264/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/chuen4802-rgb/minimum-vertex-cover-264/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Compute the exact minimum vertex cover size across up to 64 undirected graphs in pure Python — least CPU wins. Free entry ($0 fee) — $2 pot paid across top 3.

`main.py` reads a batch of graphs (up to 64 graphs of up to 40 vertices) from the single `.in` file in `$MAKEFUN_INPUT_DIR` (falling back to `/input`) and writes the exact minimum vertex cover size of each graph, one integer per line, to the matching `.out` file in `$MAKEFUN_OUTPUT_DIR` (falling back to `/output`). With no input file present it reads standard input and writes standard output, so the public sample can be checked directly.

A minimum vertex cover is the complement of a maximum independent set. Each graph is split into connected components; leaves are taken at once, paths and cycles are counted directly, a greedy independent set and a greedy clique cover settle easy components, small or sparse remainders go to a bitmask branch and bound, and larger remainders are solved as a maximum clique in the complement graph with a Tomita-style colouring bound. Python standard library only, no network.

## Run it

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 -P -s main.py
# or check the public sample over stdin:
python3 main.py < sample.txt
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
