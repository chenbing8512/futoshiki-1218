# Futoshiki Blitz Solver

[![Bounty](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![Rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/chenbing8512/futoshiki-1218/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![Reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/chenbing8512/futoshiki-1218/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Entry for the [Futoshiki Blitz: Fastest Inequality Grid Solver](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989) bounty on make.fun.

A fast Python solver for batches of Futoshiki puzzles (Latin squares with
inequality constraints between cells). It keeps a bitmask domain per cell
and propagates to a fixpoint before branching: singleton elimination across
rows and columns, inequality bounds carried through empty cells (a cell
above another loses every value up to that cell's minimum, and vice versa,
so chains tighten domains even with no givens), and hidden singles in any
touched row or column. Branching picks the smallest domain (MRV).

## Run

```sh
python3 main.py < sample.txt
```

In grading it reads the batch from `/input/<id>.in` and writes the solved
grids to `/output/<id>.out`; run by hand with no `/input` file, it reads
standard input and writes standard output.

Input: `T` puzzles; each is `N K`, N rows of givens (0 = empty), then K
lines `r1 c1 r2 c2` meaning cell (r1, c1) < cell (r2, c2), 0-based.
Output: each solved grid, N lines of N space-separated numbers.
