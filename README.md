# Futoshiki Blitz — Fastest Inequality Grid Solver

[![Competition](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![Rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/lerrboyy/futoshiki-blitz-20261217/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![Reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/lerrboyy/futoshiki-blitz-20261217/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

A single-file Python solver for batches of Futoshiki puzzles, built for
least total CPU time. It reads the batch from `/input/<id>.in` (or
`MAKEFUN_INPUT_DIR`) and writes the solved grids to `/output/<id>.out`
(or `MAKEFUN_OUTPUT_DIR`).

## How it works

- **Bitmask domains** — each cell holds an int mask of candidate values.
- **Chain bounds** — longest inequality chains give every cell a floor
  and ceiling before search starts.
- **Queue propagation** — singletons clear their row/column peers, and
  every shrink re-trims inequality neighbours (full arc consistency
  for `<`), seeded only with cells that actually changed.
- **Hidden singles + naked pairs** — per row/column bitset folds force
  a value into its only remaining cell, and two cells holding the same
  pair claim those values; only units a shrink touched are rescanned.
- **MRV search** — branch on the fewest-candidate cell (inequality
  degree breaks ties), values middle-out, copying masks per branch.

Deterministic, standard library only, no randomness.

## Run

```sh
python3 -P -s main.py   # reads /input/<id>.in, writes /output/<id>.out
```

## License

MIT — see [LICENSE](LICENSE).
