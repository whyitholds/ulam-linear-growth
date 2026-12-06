#!/usr/bin/env python3
"""The permuted control of the note's Section 8, with FIVE draws for each of the three two-frequency sequences
(dia_count.py's arm (c') with five draws: the second phase permuted among the terms of [10^6, 10^7],
which keeps both one-frequency profiles; share of the terms with |x - 1/2| + |y - 1/2| < 1/3).
Places exact for the rational line X/2^64 as in dia_count.py; the same frequencies (dia_count.py's LINES); permutation seed 20261204.
Also prints the un-permuted shares (the note's 99.28 / 99.62 / 99.71) as the gate on the bitsets.
Usage: python3 -I dia_perm5.py BITS_FOLDER"""
import os, sys
from fractions import Fraction
import numpy as np

DATA = os.path.abspath(sys.argv[1])
LO, HI = 1_000_000, 10_000_000
THIRD = 1.0 / 3.0
LINES = {(9, 17): (0.4430263893, 0.0576337046), (13, 17): (0.3837046031, 0.1167724487), (15, 19): (0.1326236361, 0.3677487502)}


def place(n, x):
    X = np.uint64(int(Fraction(x) * (1 << 64)) % (1 << 64))
    with np.errstate(over='ignore'):
        return (n.astype(np.uint64) * X).astype(np.float64) / 2.0 ** 64


prng = np.random.default_rng(20261204)
allp = []
for (a, b), (al, be) in LINES.items():
    raw = np.fromfile(os.path.join(DATA, f'u{a}_{b}.bits'), dtype=np.uint8, count=(HI + 1 + 7) // 8)
    M = np.unpackbits(raw, bitorder='little')[:HI + 1].astype(bool)
    top = np.flatnonzero(M[LO:HI + 1]) + LO
    u = np.abs(place(top, al) - 0.5); v = np.abs(place(top, be) - 0.5)
    share = float(np.mean(u + v < THIRD))
    p = np.array([float(np.mean(u + prng.permutation(v) < THIRD)) for _ in range(5)])
    allp.extend(p.tolist())
    print(f'U({a},{b}) terms {top.size}: share in D {share:.5f}; five permutations {np.round(p, 5).tolist()} '
          f'mean {p.mean():.5f} sd {p.std(ddof=1):.5f} min {p.min():.5f} max {p.max():.5f}')
allp = np.array(allp)
print(f'all fifteen: min {allp.min():.5f} max {allp.max():.5f} mean {allp.mean():.5f} sd {allp.std(ddof=1):.5f}')
