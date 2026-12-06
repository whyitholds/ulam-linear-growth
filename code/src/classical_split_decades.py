#!/usr/bin/env python3
"""The classical split by decade. Window integers (the middle third of the ring at the line theta of the classical start) split by r(n),
the number of representations as a sum of two distinct members: none / one / several; the births outside the window beside; the identity
    density = (window share) x (share 'one') + (births outside)/length
checked EXACTLY on each decade, from the regenerated bits of U(1, 2) to 10^7. The line theta is FITTED from the terms (classical_fit.py:
maximum of |sum of exp(2 pi i a theta)| over the members, started at Steinerberger's printed alpha = 2.5714474995); no constant is stored.
Usage: python3 classical_split_decades.py BITS      (BITS = u1_2.bits made by ugen to 10^7)"""
import sys
import numpy as np
from classical_fit import fit_theta, places, window, TWO64

bits_path = sys.argv[1]
NMAX = 10_000_000
raw = np.fromfile(bits_path, dtype=np.uint8, count=(NMAX + 1 + 7) // 8)
isU = np.unpackbits(raw, bitorder='little')[:NMAX + 1].astype(bool)
U = np.flatnonzero(isU).astype(np.int64)
print('members stored to %d: %d (first ten %s)' % (NMAX, U.size, U[:10].tolist()))
# r(n) by FFT
L = 1 << int(np.ceil(np.log2(2 * NMAX + 2)))
ind = np.zeros(L, dtype=np.float64); ind[U] = 1.0
f = np.fft.rfft(ind)
del ind
conv_f = np.fft.irfft(f * f, L)[:NMAX + 1]
del f
conv = np.rint(conv_f).astype(np.int64)
print('FFT rounding: max |conv - round(conv)| = %.3e' % float(np.max(np.abs(conv_f - conv))))
del conv_f
sq = np.zeros(NMAX + 1, dtype=np.int64); ev = 2 * U[2 * U <= NMAX]; sq[ev] = 1
r = (conv - sq) // 2
del conv, sq
# gate 1: the rule — member iff r = 1, at every 3 <= n <= NMAX
n_all = np.arange(3, NMAX + 1)
print('gate rule (member iff r = 1, 3 <= n <= %d): violations %d' % (NMAX, int(np.sum(isU[n_all] != (r[n_all] == 1)))))
# gate 2: direct count at 300 random n
rng = np.random.default_rng(11); bad = 0
for n in rng.integers(3, NMAX + 1, 300):
    a = U[U < n - U]; bad += int(np.sum(isU[n - a]) != r[n])
print('gate direct count at 300 random n: mismatches', bad)
# RED: flip one member near the top; the rule gate must fire
isU2 = isU.copy(); isU2[U[-5]] = False
print('RED (one member removed, rule gate on r unchanged): violations %d (must be > 0)'
      % int(np.sum(isU2[n_all] != (r[n_all] == 1))))
del isU2
# the line, fitted; exact integer places
X, strength = fit_theta(U)
print('line theta fitted from the members: theta = %.12g (|sum|/count %.6f)' % (X / TWO64, strength))
W = window(places(np.arange(NMAX + 1), X))
print('decade | length | window share | inside: none / one / several | members | births in + out | density | w x one | out/length | identity exact')
for k in range(3, 7):
    lo, hi = 10**k, 10**(k + 1)
    idx = slice(lo, hi); length = hi - lo
    w = W[idx]; rr = r[idx]; rw = rr[w]; nw = int(w.sum())
    c0, c1, c2 = int(np.sum(rw == 0)), int(np.sum(rw == 1)), int(np.sum(rw >= 2))
    out = int(np.sum(rr[~w] == 1)); members = int(isU[idx].sum())
    exact = (members == c1 + out)
    print(f'[1e{k}, 1e{k+1}) | {length} | {nw/length:.6f} | {c0/nw:.4f} / {c1/nw:.4f} / {c2/nw:.4f} | {members} | {c1} + {out} | '
          f'{members/length:.6f} | {nw/length*c1/nw:.6f} | {out/length:.2e} | {exact}; short without outside births by {out/members:.2%}')
