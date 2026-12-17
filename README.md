# Futoshiki Blitz Solver — Hidden Singles + Chain Bounds

[![make.fun competition](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989) [![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/joyrichh/makefun-u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard) [![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/joyrichh/makefun-u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Entry for the make.fun bounty [Futoshiki Blitz: Fastest Inequality Grid Solver](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989).

Solves batches of Futoshiki puzzles (Latin-square grids with inequality
clues, N=4..8, up to 32 puzzles per file) as fast as possible in pure
Python. Plain backtracking times out on these puzzles; this solver wins by
deducing more before it ever guesses:

- **Inequality-chain bounds** — the longest chain of `<` clues through a
  cell caps its possible values before search even starts.
- **Queue-driven bitmask propagation** — each cell's candidates are a
  bitmask; only cells whose candidates shrank are revisited. Singletons
  leave their row and column, and every inequality trims both cells'
  bounds through empty cells, not just filled ones.
- **Hidden singles** — a value that fits in exactly one cell of a row or
  column is placed there immediately (found with a once/twice bit trick),
  collapsing the Latin structure early and halving total solve time in
  local benchmarks against the same solver without them.
- **MRV branching** — guess only on the cell with the fewest candidates
  left (ties broken by inequality degree).

## Run

```bash
python3 main.py < sample.txt   # local check: stdin -> stdout
```

In grading it reads the batch from `/input/<id>.in` and writes the solved
grids to `/output/<id>.out`. Deterministic, standard library only, no
network. On minimal-clue 8x8 batches of 32 puzzles generated like the
hidden tests it solves the whole file in roughly 20 ms locally; the public
practice file (31 puzzles) takes about 14 ms.
