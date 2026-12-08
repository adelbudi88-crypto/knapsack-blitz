"""Exact 0/1 knapsack solver for the make.fun "0/1 Knapsack Blitz" bounty.

Reads one batch of cases from /input/<id>.in and writes one answer line per
case to /output/<id>.out. Python 3.13 standard library only. Fully
deterministic: no randomness, no clock, no hash-order dependence.

Per-case dispatch (cheapest applicable bound wins, following the four bounds
in the bounty rules -- every case meets at least one):
  * everything usable fits   -> sum of values
  * n * W <= 2_000_000        -> SWAR packed-field DP over capacities
  * n * sum(value) <= 2_000_000 -> SWAR packed-field DP over values
  * n <= 30                   -> meet in the middle
  * otherwise                 -> Pareto-frontier DP (safety net, unreachable
                                 per the rules)

SWAR packed-field DP: the whole DP array lives in one Python big-int, one
lane per capacity (or value). A lane is B value bits plus one guard bit on
top; a single big-int shift/add/subtract/max step updates every lane at
once in C. The lane-wise max uses the guard-bit trick: with guards set in
the minuend, (dp | G) - c never borrows across lanes, so the guard bit of
each lane of the difference says exactly whether dp wins that lane.
"""

import posix
from _bisect import bisect_right

_MAX_BITS = 40_000_000  # safety cap on one packed DP int (never hit per rules)


# --------------------------------------------------------------------------
# SWAR packed-field DP over capacities: lane c = best value, weight <= c.
# --------------------------------------------------------------------------
def knap_cap(items, W, sum_v):
    B = max(1, sum_v.bit_length())
    L = B + 1
    NL = W + 1
    ONES = ((1 << (NL * L)) - 1) // ((1 << L) - 1)
    G = ONES << B
    V = ONES * ((1 << B) - 1)
    vmask = [None] * (W + 1)
    dp = G
    for (w, v) in items:
        s = w * L
        vm = vmask[w]
        if vm is None:
            vm = V & ~((1 << s) - 1)
            vmask[w] = vm
        c = ((dp << s) + v * ONES) & vm
        d = dp - c
        m = d & G
        E = m - (m >> B)
        dp = c + (d & E)
        dp |= G
    return (dp >> (W * L)) & ((1 << B) - 1)


# --------------------------------------------------------------------------
# SWAR packed-field DP over values: lane v = min weight for exact value v.
# Unreachable lanes hold INF; a candidate lane below the item's value is
# masked to INF (not 0: 0 would win the min and invent phantom answers).
# --------------------------------------------------------------------------
def knap_val(items, W, sum_w, sum_v):
    maxw = 0
    for (w, v) in items:
        if w > maxw:
            maxw = w
    B = (sum_w + maxw).bit_length()
    L = B + 1
    NL = sum_v + 1
    INF = (1 << B) - 1 - maxw
    ONES = ((1 << (NL * L)) - 1) // ((1 << L) - 1)
    G = ONES << B
    V = ONES * ((1 << B) - 1)
    dp = (INF * ONES - INF) | G
    vmask = {}
    vmget = vmask.get
    lowinf = {}
    for (w, v) in items:
        s = v * L
        vm = vmget(v)
        if vm is None:
            vm = (V >> s) << s
            vmask[v] = vm
            lowinf[v] = INF * (ONES & ((1 << s) - 1))
        c = (((dp << s) + w * ONES) & vm) | lowinf[v]
        d = dp - c
        m = d & G
        E = m - (m >> B)
        dp = dp - (d & E)
    # Largest value lane whose min weight fits: compare all lanes against
    # T at once with the guard trick, then read the top set guard bit.
    T = W if W < sum_w else sum_w
    x = dp - (T + 1) * ONES
    z = G ^ (x & G)
    return (z.bit_length() - 1 - B) // L


# --------------------------------------------------------------------------
# Meet in the middle (n <= 30): enumerate both halves, Pareto-prune each,
# then pair with binary search. Exact-W pairs are included (bisect_right).
# --------------------------------------------------------------------------
def _subsets_pruned(part, W):
    subs = [(0, 0)]
    for (w, v) in part:
        subs += [(sw + w, sv + v) for (sw, sv) in subs]
    subs.sort()
    pruned = []
    best_v = -1
    for (sw, sv) in subs:
        if sw > W:
            break
        if sv > best_v:
            pruned.append((sw, sv))
            best_v = sv
    return pruned


def knap_mitm(items, W):
    n = len(items)
    h = n // 2
    A = _subsets_pruned(items[:h], W)
    B = _subsets_pruned(items[h:], W)
    bw = [w for (w, _) in B]
    best = 0
    for (wa, va) in A:
        j = bisect_right(bw, W - wa) - 1
        if j >= 0:
            tot = va + B[j][1]
            if tot > best:
                best = tot
    return best


# --------------------------------------------------------------------------
# Pareto-frontier DP (safety net): list of unbeaten (weight, value) pairs.
# --------------------------------------------------------------------------
def knap_pareto(items, W):
    fr = [(0, 0)]
    for (w, v) in items:
        new = [(sw + w, sv + v) for (sw, sv) in fr if sw + w <= W]
        merged = sorted(fr + new)
        pruned = []
        best_v = -1
        for (sw, sv) in merged:
            if sv > best_v:
                pruned.append((sw, sv))
                best_v = sv
        fr = pruned
    return max(v for _, v in fr)


# --------------------------------------------------------------------------
# Per-case dispatch.
# --------------------------------------------------------------------------
def solve_case(N, W, nums, i):
    items = []
    sw = 0
    sv = 0
    for _ in range(N):
        w = nums[i]
        v = nums[i + 1]
        i += 2
        if w <= W and v > 0:
            items.append((w, v))
            sw += w
            sv += v
    n = len(items)
    if n == 0 or W == 0 or sv == 0:
        return 0, i
    if sw <= W:
        return sv, i
    cap_ok = n * W <= 2000000 and (W + 1) * (max(1, sv.bit_length()) + 1) <= _MAX_BITS
    val_ok = n * sv <= 2000000 and (sv + 1) * ((sw + max(w for w, _ in items)).bit_length() + 1) <= _MAX_BITS
    if cap_ok and val_ok:
        cost_cap = n * (W + 1) * max(1, sv.bit_length())
        cost_val = n * (sv + 1) * max(1, sw.bit_length())
        if cost_cap <= cost_val:
            return knap_cap(items, W, sv), i
        return knap_val(items, W, sw, sv), i
    if cap_ok:
        return knap_cap(items, W, sv), i
    if val_ok:
        return knap_val(items, W, sw, sv), i
    if n <= 30:
        return knap_mitm(items, W), i
    return knap_pareto(items, W), i


def solve_bytes(data):
    nums = list(map(int, data.split()))
    T = nums[0]
    i = 1
    out = []
    for _ in range(T):
        N = nums[i]
        W = nums[i + 1]
        i += 2
        ans, i = solve_case(N, W, nums, i)
        out.append(str(ans))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = "/input"
    try:
        names = posix.listdir(in_dir)
    except OSError:
        in_dir = "input"
        names = posix.listdir(in_dir)
    in_name = None
    for nm in names:
        if nm.endswith(".in"):
            in_name = nm
            break
    if in_name is None:
        return
    with open(in_dir + "/" + in_name, "rb") as f:
        data = f.read()
    out = solve_bytes(data)
    try:
        posix.mkdir("/output")
    except FileExistsError:
        pass
    with open("/output/" + in_name[:-3] + ".out", "wb") as f:
        f.write(out)


if __name__ == "__main__":
    main()
