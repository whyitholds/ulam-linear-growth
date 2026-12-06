"""Shares of the terms of U(a, b) in the square D = {|x - 1/2| + |y - 1/2| < 1/3} on two rings, with arms. Bitsets only (made by ugen).
Places are EXACT for the rational line X/2^64: P(n) = n*X mod 2^64.
Seeds: random lines 20261203; permutations 20261204.
usage: python3 -I dia_count.py BITS_FOLDER REFIT_JSON   (BITS_FOLDER holds u{a}_{b}.bits to 10^7, REFIT_JSON is lines_refit.json)"""
import os, sys, json
from fractions import Fraction
import numpy as np

DATA = os.path.abspath(sys.argv[1])
TWO64 = 2.0 ** 64
LO, HI = 1_000_000, 10_000_000
THIRD = 1.0 / 3.0

LINES = {  # beta_a, beta_b of the two-line starts at [1e6,1e7) (table48.tsv); beta of the one-line starts (control99.tsv)
    (9, 17): (0.4430263893, 0.0576337046),
    (13, 17): (0.3837046031, 0.1167724487),
    (15, 19): (0.1326236361, 0.3677487502),
    (7, 15): (0.4304590635,),
    (7, 17): (0.1445322401,),
    (7, 19): (0.2872238107,),
}
REFIT = {tuple(int(s) for s in k.split('_')): tuple(v) for k, v in json.load(open(sys.argv[2])).items()}


def xint(x):
    return np.uint64(int(Fraction(x) * (1 << 64)) % (1 << 64))


def P(n, x):
    n = np.asarray(n, dtype=np.uint64)
    with np.errstate(over='ignore'):
        return n * xint(x)


def place(n, x):
    return P(n, x).astype(np.float64) / TWO64


def load_bits(a, b, n=HI):
    raw = np.fromfile(os.path.join(DATA, f'u{a}_{b}.bits'), dtype=np.uint8, count=(n + 1 + 7) // 8)
    return np.unpackbits(raw, bitorder='little')[:n + 1].astype(bool)


def S2(n, al, be):
    return np.abs(place(n, al) - 0.5) + np.abs(place(n, be) - 0.5)


def reader_checks(a, b, M, lines):
    """(1) member <=> exactly one representation, n in (b, 3000]; (2) hand check of places by exact Fractions on 5 members."""
    mem = np.flatnonzero(M[:3001])
    assert mem[0] == a and mem[1] == b, (a, b, mem[:3])
    bad = 0
    for n in range(b + 1, 3001):
        sm = mem[mem < n]
        r = int(np.sum(M[n - sm[sm < n - sm]]))  # pairs p < q, p + q = n
        bad += int((r == 1) != bool(M[n]))
    top = np.flatnonzero(M[LO:HI + 1]) + LO
    pick = top[[0, len(top) // 3, len(top) // 2, 2 * len(top) // 3, len(top) - 1]]
    err = 0.0
    for n in pick:
        for x in lines:
            exact = (int(n) * Fraction(repr(x))) % 1
            err = max(err, abs(float(exact) - float(place(np.array([n]), x)[0])))
    return [int(x) for x in mem[:8]], bad, err, [int(x) for x in pick]


def main():
    rng = np.random.default_rng(20261203)
    theta = rng.random((100, 2))  # the same 100 random line pairs for every start
    prng = np.random.default_rng(20261204)
    out = {}
    print('=== READER CHECKS (member <=> exactly one pair for n in (b, 3000]; exact-Fraction places at 5 top members)')
    for (a, b), lines in LINES.items():
        M = load_bits(a, b)
        first, bad, err, pick = reader_checks(a, b, M, lines)
        print(f'U({a},{b}) first {first} rule violations {bad}; max |place - exact| {err:.2e} at n {pick}')
    print()
    print('=== PART 2 (a)(b)(c)(e) TWO-LINE STARTS, members in [1e6, 1e7]')
    ints = np.arange(LO, HI + 1, dtype=np.uint64)
    for (a, b) in [(9, 17), (13, 17), (15, 19)]:
        M = load_bits(a, b)
        top = (np.flatnonzero(M[LO:HI + 1]) + LO).astype(np.uint64)
        al, be = LINES[(a, b)]
        u = place(top, al) - 0.5; v = place(top, be) - 0.5
        S = np.abs(u) + np.abs(v)
        k = int(np.argmax(S))
        r = {'n': len(top)}
        for t in (0.30, THIRD, 0.36):
            r[t] = float(np.mean(S < t))
        nout = int(np.sum(S >= THIRD))
        print(f'U({a},{b}) members {len(top)}: share S<0.30 {r[0.30]:.5f}  S<1/3 {r[THIRD]:.5f}  S<0.36 {r[0.36]:.5f}; '
              f'S>=1/3: {nout}; max S {S[k]:.5f} at n = {int(top[k])} (u {u[k]:+.4f}, v {v[k]:+.4f})')
        print(f'   quantiles .99/.999/.9999 of S: {np.round(np.quantile(S, [.99, .999, .9999]), 4)}; max |u| {np.abs(u).max():.4f}, max |v| {np.abs(v).max():.4f}')
        o = S >= THIRD
        if nout:
            print(f'   the S>=1/3 members: |v|>|u| (line-b corner side) {np.mean(np.abs(v[o]) > np.abs(u[o])):.3f}; '
                  f'odd {np.mean(top[o] % 2 == 1):.3f}; in [1e6,3.16e6) {np.mean(top[o] < 3_162_278):.3f} '
                  f'(all members there {np.mean(top < 3_162_278):.3f}); S-1/3 median {np.median(S[o]) - THIRD:.4f}')
        # by height
        lo_ = top < 3_162_278
        print(f'   by height: share S<1/3 on [1e6, 10^6.5) {np.mean(S[lo_] < THIRD):.5f}, on [10^6.5, 1e7] {np.mean(S[~lo_] < THIRD):.5f}')
        # knob: the refit line
        ra, rb = REFIT[(a, b)]
        Sr = S2(top, ra, rb)
        print(f'   refit line (knob 2): share S<1/3 {np.mean(Sr < THIRD):.5f}, max S {Sr.max():.5f}')
        # own rhombus of the family |u|/h_a + |v|/h_b < 1 with h_a = 1/(6(1-t)), h_b = 1/(6t), t grid 0.30..0.70 step 0.005
        best = None
        for t in np.arange(0.300, 0.7001, 0.005):
            ha, hb = 1 / (6 * (1 - t)), 1 / (6 * t)
            sh = float(np.mean(np.abs(u) / ha + np.abs(v) / hb < 1))
            if best is None or sh > best[1] + 1e-12:
                best = (round(float(t), 3), sh, ha, hb)
        print(f'   own rhombus (the family of rhombi): best t {best[0]} (h_a {best[2]:.4f}, h_b {best[3]:.4f}) share inside {best[1]:.5f}; '
              f'the square t = 0.5 is the S<1/3 share above')
        # (c) random-line arm
        arm = np.array([np.mean(S2(top, th[0], th[1]) < THIRD) for th in theta])
        print(f'   (c) ARM 100 random line pairs (seed 20261203): share S<1/3 mean {arm.mean():.5f} sd {arm.std(ddof=1):.5f} '
              f'min {arm.min():.5f} max {arm.max():.5f}')
        # (c') permutation arm : keeps both one-line profiles, breaks the pairing
        parm = []
        for _ in range(20):
            parm.append(float(np.mean(np.abs(u) + np.abs(prng.permutation(v)) < THIRD)))
        parm = np.array(parm)
        print(f'   (c\') ARM 20 permutations of ring-2 places among members (seed 20261204; keeps both one-ring profiles): '
              f'share S<1/3 mean {parm.mean():.5f} min {parm.min():.5f} max {parm.max():.5f}')
        # (e) density, parity, equidistribution of integers on the square
        Si = S2(ints, al, be); inD = Si < THIRD
        odd = (ints % 2 == 1)
        dens = len(top) / len(ints)
        print(f'   (e) member density in [1e6,1e7] {dens:.5f} (2/9 = 0.22222, 1/3); odd members {np.mean(top % 2 == 1):.5f}; '
              f'density among odd integers {np.sum(top % 2 == 1) / np.sum(odd):.5f}')
        print(f'       integers with S<1/3: all {inD.mean():.5f}, odd {inD[odd].mean():.5f}, even {inD[~odd].mean():.5f}; '
              f'members / (integers with S<1/3) {np.sum(S < THIRD) / inD.sum():.5f}; members / (odd integers with S<1/3) '
              f'{np.sum((S < THIRD) & (top % 2 == 1)) / np.sum(inD & odd):.5f}')
        del Si, inD
        out[(a, b)] = r
    print()
    print('=== PART 2 (d) KNOWN ANSWER — one-line starts and their arms: share |x - 1/2| < 1/6 (the middle third)')
    for (a, b) in [(7, 15), (7, 17), (7, 19)]:
        M = load_bits(a, b)
        top = (np.flatnonzero(M[LO:HI + 1]) + LO).astype(np.uint64)
        (al,) = LINES[(a, b)]
        d = np.abs(place(top, al) - 0.5)
        arm = np.array([np.mean(np.abs(place(top, th[0]) - 0.5) < 1 / 6) for th in theta])
        (rf,) = REFIT.get((a, b), (al,))
        dr = np.abs(place(top, rf) - 0.5)
        print(f'U({a},{b}) members {len(top)}: share |x-1/2|<1/6 {np.mean(d < 1/6):.5f} (outside {int(np.sum(d >= 1/6))}); '
              f'max |x-1/2| {d.max():.5f}; refit line {np.mean(dr < 1/6):.5f}; ARM 100 random lines mean {arm.mean():.5f} '
              f'min {arm.min():.5f} max {arm.max():.5f}; density {len(top) / (HI - LO + 1):.5f}')


if __name__ == '__main__':
    main()
