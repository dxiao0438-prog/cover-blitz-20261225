# Set Cover Blitz: Minimum Subsets in Least CPU

[![make.fun](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/dxiao0438-prog/cover-blitz-20261225/rank.svg)](https://make.fun/)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/dxiao0438-prog/cover-blitz-20261225/reward.svg)](https://make.fun/)

Exact minimum set cover for batches of instances (universe up to 40
elements, up to 64 subsets per instance), in pure Python 3.13, standard
library only, as fast as possible.

The program reads the single input file from `MAKEFUN_INPUT_DIR`
(falling back to `/input`) and writes one answer per instance — the
fewest subsets that cover the universe, or `-1` if some element is in
no subset — to the matching `.out` file in `MAKEFUN_OUTPUT_DIR`
(falling back to `/output`).

## Method

Subsets are bit masks. Dominated subsets are dropped and elements are
renumbered rarest-first. A size bound plus greedy packing bounds (sets
of elements pairwise sharing no subset) give a lower bound; then a
decision search tries that many subsets, one more, and so on. The
search branches on the rarest uncovered element, tries only maximal
gains in decreasing order, memoizes failed uncovered masks, and prunes
with packing bounds refined by the best gain each packing element's
covering subset can achieve (in two element orders).

Run it with:

```sh
python3 -P -s main.py
```
