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

## Method

Per case, the solver picks the cheapest exact method for the bound that
case meets (every case meets at least one, per the bounty rules):

- **Everything fits** — answer is the sum of values, O(n).
- **n × W ≤ 2,000,000** — SWAR packed-field DP over capacities.
- **n × Σvalue ≤ 2,000,000** — SWAR packed-field DP over values.
- **n ≤ 30** — meet in the middle (Pareto-pruned halves + binary search).
- Otherwise — Pareto-frontier DP (safety net).

The core is the **SWAR packed-field DP**: the whole DP array lives in one
Python big-int, one lane per capacity (or value). A lane is B value bits
plus one guard bit on top, so a single big-int shift / add / subtract
updates every lane at once in C. The lane-wise max uses the guard-bit
trick — with guards set in the minuend, `(dp | G) - c` never borrows
across lanes, so each lane's guard bit says exactly whether `dp` wins
that lane. No per-cell Python loop, no sleep, no timing tricks; fully
deterministic, two runs write byte-identical output.

## Local gate (measured 8 Dec 2026, this machine)

- 4/4 public examples correct, byte-identical to the kit references.
- Deterministic: 2 runs over the same input write identical bytes.
- Dev CPU (4 public examples, `time.process_time()`): ~20 ms total,
  dominated by `p1-practice` (20 cases × ~100 items) at ~19 ms.
- Synthetic hidden suite (f01–f10 shapes from the rules) + cross-check
  vs Pareto/brute-force reference: 100% correct.
- Repo < 1 MiB, stdlib only, no compiled/binary/generated files.
