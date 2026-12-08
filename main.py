# Knapsack Blitz v2 — exact 0/1 knapsack solver.
#
# Method (varian B, resep terukur): LP core reduction + SWAR packed-field DP
# atas core residual. Per case:
#   1. Buang item tak terpakai (w > W) dan item bernilai 0 (tak pernah membantu).
#   2. Semua muat (Σw <= W) -> jawaban Σv.
#   3. LP core reduction: urut densitas v/w desc; satu pass menghitung bound LP
#      fractional + incumbent greedy; gap = ceil(LP) - greedy; λ = densitas item
#      kritis; fix IN bila v - λw > gap + 1, fix OUT bila -(v - λw) > gap + 1,
#      sisanya = core. (Epsilon +1: pengaman float; fixing tetap aman karena
#      threshold melebihi gap sejati.)
#   4. Core diselesaikan SWAR cap-DP (atau value-DP / MITM, mana yang termurah
#      menurut ukuran integer-nya); jawaban = base_v + hasil core.
#   5. Safety net: Pareto frontier.
#
# SWAR packed-field DP: seluruh array DP hidup dalam satu Python big-int,
# satu lane per kapasitas (atau per nilai). Satu operasi big-int = satu langkah
# DP untuk semua lane sekaligus, di C. Lane menyimpan nilai terbaik (cap-DP:
# bobot <= kapasitas lane; value-DP: bobot minimum), B bit nilai + 1 guard bit;
# max/min lane-wise via trik guard-bit: dengan guard di minuend, (x | G) - y
# tak pernah borrow antar lane, jadi guard bit tiap lane bilang tepat siapa
# yang menang lane itu. Cap-DP memakai mask lane-rendah per bobot agar lane
# kapasitas < w tidak jadi jawaban hantu.
#
# I/O: baca batch dari /input/<id>.in, tulis jawaban ke /output/<id>.out.
# stdin tertutup, stdout tak dibaca. Deterministik penuh, tanpa sleep/timing
# trick. Python 3.13 stdlib saja.

import os
from bisect import bisect_right
from math import ceil

# ---------------------------------------------------------------- SWAR core

def knap_cap(items, W):
    """Max value dengan bobot <= W (semantik at-most + mask lane rendah).

    items: list of (w, v), w >= 1, v >= 1. Lane c menyimpan nilai terbaik
    dengan bobot <= c (monoton). Transisi: cand = (dp << wL) + v; lane
    0..w-1 di-mask 0 (item berbobot w tak bisa masuk kapasitas < w -- tanpa
    mask ini lane tersebut jadi jawaban hantu). Jawaban = lane W.
    """
    total_v = 0
    for _, v in items:
        total_v += v
    if total_v == 0 or W <= 0 or not items:
        return 0
    B = total_v.bit_length()
    L = B + 1
    lanes = W + 1
    repunit = ((1 << (lanes * L)) - 1) // ((1 << L) - 1)
    ONES = repunit * ((1 << B) - 1)
    G = repunit << B
    one_b = (1 << B) - 1
    # Broadcast v yang sudah di-shift per bobot w: lane 0..w-1 tetap 0
    # (item berbobot w tak bisa masuk kapasitas < w -- tanpa ini lane
    # tersebut jadi jawaban hantu). Cache per w.
    rshift = {}
    dp = 0
    for w, v in items:
        rs = rshift.get(w)
        if rs is None:
            rs = repunit << (w * L)
            rshift[w] = rs
        cand = ((dp << (w * L)) + v * rs) & ONES
        # Max lane-wise (dp vs cand): guard 1 bila dp >= cand.
        diff = (dp | G) - cand
        win = (diff & G) >> B
        mask = win * one_b
        dp = cand ^ ((dp ^ cand) & mask)
    return (dp >> (W * L)) & one_b


def knap_val(items, W):
    """Max value dengan min-weight DP atas nilai (dual).

    Lane val menyimpan bobot minimum untuk nilai TEPAT val, INF = W+1 bila tak
    tercapai. Jawaban = val terbesar dengan lane <= W.
    """
    total_v = 0
    maxw = 0
    for w, v in items:
        total_v += v
        if w > maxw:
            maxw = w
    if total_v == 0 or not items:
        return 0
    INF = W + 1
    B = (INF + maxw).bit_length()
    L = B + 1
    lanes = total_v + 1
    repunit = ((1 << (lanes * L)) - 1) // ((1 << L) - 1)
    ONES = repunit * ((1 << B) - 1)
    G = repunit << B
    dp = INF * repunit - INF  # semua lane INF, lane 0 = 0
    for w, v in items:
        cand = ((dp << (v * L)) + w * repunit) & ONES
        # Lane 0..v-1 hasil shift-in 0 -> harus INF (tak bisa capai nilai < v
        # dengan mengambil item bernilai v).
        low = ((1 << (v * L)) - 1) // ((1 << L) - 1)
        cand |= INF * low
        cand &= ONES
        # Min lane-wise (dp vs cand): guard 1 bila cand >= dp (dp menang).
        t = (cand | G) - dp
        win = (t & G) >> B
        mask = win * ((1 << B) - 1)
        dp = (dp & mask) | (cand & ~mask)
        dp &= ONES
    # Lane tertinggi dengan dp <= W: lane "buruk" bila dp >= INF.
    t2 = (dp | G) - INF * repunit
    bad = (t2 & G) >> B
    good = repunit ^ bad
    return (good.bit_length() - 1) // L


def knap_mitm(items, W):
    """Meet-in-the-middle eksak atas core kecil, Pareto-pruned."""
    n = len(items)
    half = n // 2

    def subsets(part):
        res = [(0, 0)]
        for w, v in part:
            res = res + [(w + sw, v + sv) for sw, sv in res if w + sw <= W]
        res.sort(key=lambda p: (p[0], -p[1]))
        pruned = []
        best = -1
        for w, v in res:
            if v > best:
                pruned.append((w, v))
                best = v
        return pruned

    pa = subsets(items[:half])
    pb = subsets(items[half:])
    bw = [w for w, _ in pb]
    bv = [v for _, v in pb]
    best = 0
    for w, v in pa:
        j = bisect_right(bw, W - w) - 1
        if j >= 0:
            tot = v + bv[j]
            if tot > best:
                best = tot
    return best


def knap_pareto(items, W):
    """Safety net: Pareto frontier (weight, value) tak-terdominasi."""
    frontier = [(0, 0)]
    for w, v in items:
        new = [(w + fw, v + fv) for fw, fv in frontier if w + fw <= W]
        merged = frontier + new
        merged.sort(key=lambda p: (p[0], -p[1]))
        pruned = []
        best = -1
        for mw, mv in merged:
            if mv > best:
                pruned.append((mw, mv))
                best = mv
        frontier = pruned
    return frontier[-1][1] if frontier else 0


# ---------------------------------------------------------------- dispatch

def solve_core(core, W):
    """Selesaikan core residual (Wres) dengan metode termurah menurut ukuran int."""
    n = len(core)
    if n == 0 or W <= 0:
        return 0
    sum_v = 0
    maxw = 0
    for w, v in core:
        sum_v += v
        if w > maxw:
            maxw = w
    cap_bits = (W + 1) * ((sum_v + 1).bit_length() + 1)
    val_bits = (sum_v + 1) * ((W + 1 + maxw).bit_length() + 1)
    if cap_bits <= 300000 and cap_bits <= val_bits:
        return knap_cap(core, W)
    if val_bits <= 300000:
        return knap_val(core, W)
    if n <= 36:
        return knap_mitm(core, W)
    if cap_bits <= val_bits:
        return knap_cap(core, W)
    return knap_val(core, W)


def solve_case(items_raw, W):
    """Satu case. items_raw: item usable (w <= W)."""
    free_v = 0
    items = []
    total_w = 0
    total_v = 0
    for w, v in items_raw:
        if v <= 0:
            continue
        if w <= 0:
            free_v += v  # bobot 0: gratis, selalu ambil (di luar spek, pengaman)
        else:
            items.append((w, v))
            total_w += w
            total_v += v
    if not items:
        return free_v
    if total_w <= W:
        return free_v + total_v
    # --- LP core reduction (satu pass LP+greedy, satu pass fix) ---
    # Greedy TIDAK berhenti di item kritis: setelah bound LP ketemu, lanjut
    # scan dan ambil item kecil yang masih muat di sisa kapasitas -- incumbent
    # yang lebih kuat -> gap lebih kecil -> core lebih kecil.
    items.sort(key=lambda p: p[1] / p[0], reverse=True)
    rem = W
    lp = 0.0
    greedy = 0
    lam = 0.0
    lam_set = False
    for i, (w, v) in enumerate(items):
        if not lam_set:
            if w <= rem:
                lp += v
                greedy += v
                rem -= w
                if rem == 0:
                    if i + 1 < len(items):
                        nw, nv = items[i + 1]
                        lam = nv / nw
                    else:
                        lam = v / w
                    lam_set = True
            else:
                lam = v / w
                lp += v * (rem / w)
                lam_set = True
        elif w <= rem:
            # LP sudah selesai; isi sisa kapasitas (greedy lanjut).
            greedy += v
            rem -= w
    if not lam_set:
        lam = items[-1][1] / items[-1][0]
    gap = ceil(lp) - greedy
    thr = gap + 1  # epsilon pengaman float
    base_w = 0
    base_v = 0
    core = []
    for w, v in items:
        rc = v - lam * w
        if rc > thr:
            base_w += w
            base_v += v
        elif -rc > thr:
            pass
        else:
            core.append((w, v))
    if base_w > W:
        # Anomali float (seharusnya tak terjadi): selesaikan tanpa core.
        return free_v + solve_core(items, W)
    Wres = W - base_w
    core = [(w, v) for w, v in core if w <= Wres]
    if not core:
        return free_v + base_v
    return free_v + base_v + solve_core(core, Wres)


# ---------------------------------------------------------------- I/O

def solve_batch(nums):
    if not nums:
        return []
    T = nums[0]
    idx = 1
    a = nums
    answers = []
    for _ in range(T):
        if idx + 1 >= len(a):
            break
        N = a[idx]
        W = a[idx + 1]
        idx += 2
        end = idx + 2 * N
        items = [(a[j], a[j + 1]) for j in range(idx, end, 2) if a[j] <= W]
        idx = end
        answers.append(str(solve_case(items, W)))
    return answers


def main():
    in_dir = '/input'
    out_dir = '/output'
    try:
        os.makedirs(out_dir, exist_ok=True)
    except OSError:
        pass
    for name in os.listdir(in_dir):
        if not name.endswith('.in'):
            continue
        with open(os.path.join(in_dir, name), 'rb') as f:
            data = f.read()
        nums = list(map(int, data.split()))
        out = solve_batch(nums)
        with open(os.path.join(out_dir, name[:-3] + '.out'), 'w') as f:
            f.write('\n'.join(out) + ('\n' if out else ''))


if __name__ == '__main__':
    main()
