"""Checks the statements about runs (the window lemma, the run bound, the equality case, the starts with s >= 2) from the definition (ulamgen.generate), with REDs.
Run: python3 runbound_check_all.py   (cwd = the work folder). Prints a summary; exits 1 on any GREEN failure."""
import random
import sys
from fractions import Fraction as F

import numpy as np

from ulamgen import generate

FAIL = []


def runs_of(mem):
    """maximal runs (s, r) of consecutive members."""
    out = []
    n = len(mem) - 1
    i = 1
    while i <= n:
        if mem[i]:
            j = i
            while j + 1 <= n and mem[j + 1]:
                j += 1
            out.append((i, j - i + 1))
            i = j + 1
        else:
            i += 1
    return out


def lemma1_viol(mem, maxB, s, r, strict_m=True, need_above_basis=True):
    """Lemma 1: run {s..s+r-1} in A, n in A, n > maxB  =>  #{m in A: m > s+r-1, n-s-r+1 <= m <= n-s} <= 1.
    Returns the list of violating n (first 5) and their count."""
    N = len(mem) - 1
    P = np.concatenate([[0], np.cumsum(mem[1:].astype(np.int64))])  # P[k] = #members in [1, k]
    lo_floor = s + r if strict_m else 1
    bad = []
    nb = 0
    for n in np.nonzero(mem)[0]:
        if need_above_basis and n <= maxB:
            continue
        hi = n - s
        lo = max(n - s - r + 1, lo_floor)
        if hi < lo:
            continue
        c = P[hi] - P[lo - 1]
        if c >= 2:
            nb += 1
            if len(bad) < 5:
                bad.append(int(n))
    return nb, bad


def three_consec_viol(mem, maxB, r, a_min=None, c_min=None):
    """Theorem 1 at s = 1: consecutive members a<b<c with a > r and c > maxB have c - a >= r + 1."""
    a_min = r + 1 if a_min is None else a_min
    c_min = maxB + 1 if c_min is None else c_min
    M = np.nonzero(mem)[0]
    out = []
    for k in range(len(M) - 2):
        a, b, c = M[k], M[k + 1], M[k + 2]
        if a >= a_min and c >= c_min and c - a < r + 1:
            out.append((int(a), int(b), int(c)))
    return out


def max_window(mem, y0, T):
    """largest member count over windows [y, y+T-1] with y >= y0 inside [1, N]."""
    N = len(mem) - 1
    P = np.concatenate([[0], np.cumsum(mem[1:].astype(np.int64))])
    ys = np.arange(y0, N - T + 2)
    if len(ys) == 0:
        return None
    return int((P[ys + T - 1] - P[ys - 1]).max())


def prefix_run(mem):
    r = 0
    while r + 1 < len(mem) and mem[r + 1]:
        r += 1
    return r


def world_checks(B, N, label, allruns=True, sub=False):
    mem = generate(B, N)
    maxB = max(B)
    r1 = prefix_run(mem)
    res = {"label": label, "r1": r1, "nruns": 0}
    # Lemma 1 on every maximal run (and optionally every sub-run) of A below N/3
    runs = runs_of(mem) if allruns else ([(1, r1)] if r1 else [])
    tested = 0
    for (s, L) in runs:
        if s + L - 1 > N // 3:
            break
        if L < 1:
            continue
        cand = [(s, L)]
        if sub:
            cand = [(s + i, l) for i in range(L) for l in range(1, L - i + 1)]
        for (ss, rr) in cand:
            tested += 1
            nb, bad = lemma1_viol(mem, maxB, ss, rr)
            if nb:
                FAIL.append((label, "lemma1", ss, rr, bad))
            # the window count: intervals of length s+r starting above max(maxB, s+r-1) hold <= s+1
            y0 = max(maxB, ss + rr - 1) + 1
            w = max_window(mem, y0, ss + rr)
            if w is not None and w > ss + 1:
                FAIL.append((label, "window", ss, rr, w))
    res["nruns"] = tested
    # Theorem 1 at the run 1..r1
    if r1 >= 1:
        v = three_consec_viol(mem, maxB, r1)
        if v:
            FAIL.append((label, "thm1", r1, v[:3]))
    return mem, res


def main():
    random.seed(20261203)
    log = []
    N = 6000
    worlds = []
    # A: basis exactly 1..r
    for r in range(1, 61):
        worlds.append((list(range(1, r + 1)), f"A r={r}"))
    # B: 1..r plus 1-3 sparse extras in (r+1, 4r]
    for r in range(2, 41):
        for k in (1, 2, 3):
            ex = random.sample(range(r + 2, 4 * r + 3), k)
            worlds.append((list(range(1, r + 1)) + ex, f"B r={r} ex={sorted(ex)}"))
    # C: 1..r plus a dense random half of (r+1, 3r]
    for r in range(3, 31):
        ex = [x for x in range(r + 2, 3 * r + 1) if random.random() < 0.5]
        worlds.append((list(range(1, r + 1)) + ex, f"C r={r} dense({len(ex)})"))
    # D: 1..r plus a far cluster (the 'above the basis' boundary)
    for r in (3, 5, 8, 12):
        X = 10 * r + 7
        worlds.append((list(range(1, r + 1)) + [X, X + 1, X + 2], f"D r={r} cluster at {X}"))
    # E: 1..r members but not all declared (born)
    for Bb in ([1, 2], [1, 2, 3], [1, 3], [1, 2, 4], [1, 2, 3, 5], [1, 4], [2, 3], [1, 5]):
        worlds.append((Bb, f"E B={Bb}"))
    # F: runs not at 1: starts {s..s+r-1} and random bases holding a run
    for s in range(2, 7):
        for r in (3, 5, 8, 13, 20, 30):
            worlds.append((list(range(s, s + r)), f"F SP(s={s},r={r})"))
    for t in range(30):
        s = random.randint(2, 15)
        r = random.randint(2, 25)
        ex = random.sample([x for x in range(1, s + r + 40) if not (s <= x < s + r)], random.randint(1, 4))
        worlds.append((list(range(s, s + r)) + ex, f"F' run[{s},{s+r-1}] ex={sorted(ex)}"))
    worlds.append(([1] + list(range(3, 31)), "RED: 1..30 without 2"))

    nw = 0
    nruns = 0
    for (B, lab) in worlds:
        _, res = world_checks(B, N, lab, sub=(nw % 7 == 0))
        nw += 1
        nruns += res["nruns"]
    log.append(f"GREEN: worlds={nw}, N={N}, runs tested (Lemma 1 + window count)={nruns}, failures={len(FAIL)}")
    c1 = [B for (B, lab) in worlds if 1 in B]; pr = lambda B: next(r for r in range(len(B) + 1) if r + 1 not in B)
    log.append(f"  of them containing 1: {len(c1)} (the run 1, ..., r in the set: r = 1 in {sum(pr(B) == 1 for B in c1)}, r >= 2 in {sum(pr(B) >= 2 for B in c1)}); not containing 1: {nw - len(c1)}")
    for f in FAIL[:10]:
        log.append(f"  FAIL {f}")

    # Theorem 1 exhaustive small: every basis B subset of [1, 14] containing 1..r (r = prefix run of A)
    cnt = 0
    for mask in range(1 << 13):
        B = [1] + [i + 2 for i in range(13) if mask >> i & 1]
        mem = generate(B, 700)
        r1 = prefix_run(mem)
        v = three_consec_viol(mem, max(B), r1)
        nb, bad = lemma1_viol(mem, max(B), 1, r1)
        if v or nb:
            FAIL.append(("exh", B, v[:2], bad))
        cnt += 1
    log.append(f"GREEN exhaustive: all {cnt} bases B with 1 in B, B in [1,14], N=700: Thm 1 and Lemma 1 at the prefix run; failures so far={len(FAIL)}")

    # ---- REDs: the hypotheses at the boundary
    mem = generate([1, 2], 2000)
    v = three_consec_viol(mem, 2, 4, a_min=4)  # allow a = r
    log.append(f"RED a=r (classical, r=4, a>=4 allowed): {v[:3]}  -> fires={bool(v)}")
    v = three_consec_viol(mem, 2, 4)
    log.append(f"GREEN classical a>=6 (a>r=4): violations={len(v)}")
    nb, bad = lemma1_viol(mem, 2, 1, 4, strict_m=False)
    log.append(f"RED m>r dropped (classical, s=1,r=4): {nb} violations, first n={bad}")
    memD = generate([1, 2, 3, 37, 38, 39], 2000)
    v = three_consec_viol(memD, 39, 3, c_min=1)
    log.append(f"RED c>max B dropped (B=1..3 + 37,38,39): {v[:3]} -> fires={bool(v)}")
    memL = generate([1] + list(range(3, 31)), 3000)
    v = three_consec_viol(memL, 30, 30, a_min=31)
    log.append(f"RED (1..30 without 2, claimed r=30): {len(v)} triples with span < 31, first {v[:2]}; prefix run r={prefix_run(memL)}")
    # checker's own RED: plant a member
    memP = generate(list(range(1, 9)), 3000).copy()
    M = np.nonzero(memP)[0]
    a = int(M[M > 200][0])
    memP[a + 3] = True  # one planted false member 3 beyond a true one
    v = three_consec_viol(memP, 8, 8)
    nb, bad = lemma1_viol(memP, 8, 1, 8)
    log.append(f"RED planted member {a+3} three after member {a} (B=1..8): Thm-1 checker fires={bool(v)} {v[:1]}; Lemma-1 checker fires={nb > 0} {bad[:2]}")

    # ---- equality: basis 1..r, the window count beyond the early terms
    eq = []
    for r in range(2, 41):
        mem = generate(list(range(1, r + 1)), 40 * (r + 1) + 200)
        Nn = len(mem) - 1
        P = np.concatenate([[0], np.cumsum(mem[1:].astype(np.int64))])
        y0 = Nn // 2
        ws = [int(P[y + r] - P[y - 1]) for y in range(y0, Nn - r)]
        eq.append((r, min(ws), max(ws)))
    exact = [r for (r, a, b) in eq if a == 2 and b == 2]
    log.append(f"EQUALITY (B = 1..r, second half of [1, 40(r+1)+200]): every window of r+1 holds exactly 2 at r in {exact}")
    log.append(f"   others (r, min, max): {[e for e in eq if e[0] not in exact]}")
    # long-window density in U(1,2) itself
    mem = generate([1, 2], 20000)
    log.append(f"classical: max count in windows of 5 above 4: {max_window(mem, 5, 5)}; of 5 from y=3: {max_window(mem, 3, 5)}")

    # ---- (e): runs not at 1
    rows = []
    for m in range(1, 9):
        for L in (6, 8, 10, 14, 20, 30, 8 * m - 2):
            if L < 6:
                continue
            P_ = L + 3 * m - 2
            mem = generate(list(range(m, m + L)), 60 * P_ + 50 * L)
            Nn = len(mem) - 1
            Pc = np.concatenate([[0], np.cumsum(mem[1:].astype(np.int64))])
            y0 = Nn // 2
            T = 10 * P_
            dens = max(int(Pc[y + T - 1] - Pc[y - 1]) for y in range(y0, Nn - T + 1)) / T
            rows.append((m, L, F(dens).limit_denominator(1000), F(m + 1, P_), F(2, L + 1), F(m + 1, m + L)))
    exceed = [(m, L) for (m, L, d, cf, b1, bs) in rows if d > b1]
    over_s = [(m, L) for (m, L, d, cf, b1, bs) in rows if d > bs]
    log.append("(e) SP(m, L): (m, L, measured window density over 10 periods, (m+1)/(L+3m-2), 2/(L+1), (s+1)/(s+r))")
    for row in rows:
        if row[1] in (6, 20, 8 * row[0] - 2):
            log.append("   " + str(tuple(str(x) for x in row)))
    log.append(f"(e) 2/(r+1) EXCEEDED at {len(exceed)} of {len(rows)} cells (all with m >= 2: {all(m >= 2 for m, _ in exceed)}); (s+1)/(s+r) exceeded at {len(over_s)}")
    fam = [(m, F(m + 1, 11 * m - 4)) for m in range(4, 9)]
    log.append(f"(e) the family L = 8m - 2: densities {[(m, str(d)) for m, d in fam]} all > 1/11")

    for line in log:
        print(line)
    print(f"TOTAL GREEN FAILURES: {len(FAIL)}")
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
