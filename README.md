# Knapsack Blitz — Exact 0/1 Knapsack Solver

[![Competition](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![Rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/adelbudi88-crypto/knapsack-blitz/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![Reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/adelbudi88-crypto/knapsack-blitz/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver for the [make.fun 0/1 Knapsack Blitz bounty](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313): fastest exact answer wins. One file, `main.py`, Python 3.13 standard library only, no network.

## How it runs

The harness runs `main.py` once per test case. The program reads the batch
from `/input/<id>.in` (standard input is closed, standard output is not
read) and writes one answer line per case to `/output/<id>.out`:

```
T
N W
weight value
...
```

## Method (v2 — LP core reduction + SWAR-on-core)

Per case, the solver first drops unusable items (weight > W) and zero-value
items, then:

- **Everything fits** — answer is the sum of values, O(n).
- **LP core reduction** — items sorted by density (value/weight) descending;
  one pass computes the fractional-LP bound and a greedy incumbent;
  gap = ceil(LP) − greedy, λ = density of the critical item. An item is
  fixed IN when v − λ·w > gap + 1, fixed OUT when −(v − λ·w) > gap + 1
  (the +1 is a float-safety epsilon); the rest form the core, typically
  ~11 items out of ~101. Answer = base value + core optimum.
- **Core solver** — SWAR packed-field DP over the residual capacity (or the
  value-DP dual, or meet-in-the-middle for tiny cores with huge capacities),
  whichever has the smallest packed integer. Safety net: Pareto frontier.

The core is the **SWAR packed-field DP**: the whole DP array lives in one
Python big-int, one lane per capacity (or value). A lane is B value bits
plus one guard bit on top, storing value+1 (0 = unreachable), so a single
big-int shift / add / subtract updates every lane at once in C. The
lane-wise max uses the guard-bit trick — with guards set in the minuend,
`(dp | G) - c` never borrows across lanes, so each lane's guard bit says
exactly whether `dp` wins that lane. No per-cell Python loop, no sleep, no
timing tricks; fully deterministic, two runs write byte-identical output.
