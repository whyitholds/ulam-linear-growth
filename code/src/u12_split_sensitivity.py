#!/usr/bin/env python3
"""A check of the note's Section 7.1 (the classical sequence on the summand strip), at the frequency PRINTED
to twelve digits, theta12 = 0.409258580317, taken as the exact rational 409258580317 / 10^12.
(1) Gate: the bitset of U(1,2) to 10^7 (the package's ugen output) is checked by an FFT recount of every integer's representations
    (member <=> exactly one representation as a sum of two distinct members, 3 <= n <= 10^7), with a RED (one member removed).
(2) The split by decade at theta12: the integers of the open middle third split by r(n) into none / one / several; members;
    births in the arc + outside; the arc's share w; the shortfall without the outside births. Exact integer phases (n*num mod 10^12).
(3) The sensitivity: over theta in [theta12 - 2e-10, theta12 + 2e-10] the number of members of [10^6, 10^7) whose phase is outside
    the open middle third, by an EXACT sweep of the crossing events (Fractions): its minimum, its maximum, where they are reached,
    and its value at theta12. Also, the same count at Steinerberger's printed alpha = 2.5714474995 (theta = alpha / 2 pi, float).
Usage: python3 -I u12_split_sensitivity.py U1_2_BITS"""
import sys, math
from fractions import Fraction
import numpy as np

NMAX = 10_000_000
NUM, DEN = 409258580317, 10 ** 12
DELTA = Fraction(2, 10 ** 10)

raw = np.fromfile(sys.argv[1], dtype=np.uint8, count=(NMAX + 1 + 7) // 8)
isU = np.unpackbits(raw, bitorder='little')[:NMAX + 1].astype(bool)
U = np.flatnonzero(isU).astype(np.int64)
print('members to %d: %d; first ten %s' % (NMAX, U.size, U[:10].tolist()))
assert U[:6].tolist() == [1, 2, 3, 4, 6, 8]

# (1) the gate
L = 1 << int(math.ceil(math.log2(2 * NMAX + 2)))
ind = np.zeros(L); ind[U] = 1.0
f = np.fft.rfft(ind); del ind
cf = np.fft.irfft(f * f, L)[:NMAX + 1]; del f
conv = np.rint(cf).astype(np.int64)
print('FFT rounding max %.2e' % float(np.max(np.abs(cf - conv)))); del cf
sq = np.zeros(NMAX + 1, dtype=np.int64); sq[2 * U[2 * U <= NMAX]] = 1
r = (conv - sq) // 2; del conv, sq
n_all = np.arange(3, NMAX + 1)
viol = int(np.sum(isU[n_all] != (r[n_all] == 1)))
print('GATE member <=> r = 1 on 3..10^7: violations', viol)
isU2 = isU.copy(); isU2[U[-7]] = False
red = int(np.sum(isU2[n_all] != (r[n_all] == 1))); del isU2
print('RED one member removed: violations', red, '(must be > 0)')
if viol or not red:
    sys.exit('GATE FAILED')

# (2) the split at theta12
ns = np.arange(NMAX + 1, dtype=np.int64)
m = (ns * NUM) % DEN                       # exact: n*NUM <= 4.1e18 < 2^63
inarc = (3 * m > DEN) & (3 * m < 2 * DEN)  # open middle third
print('decade | w | none / one / several | members | in + out | shortfall without out')
for k in range(3, 7):
    lo, hi = 10 ** k, 10 ** (k + 1)
    w = inarc[lo:hi]; rr = r[lo:hi]; rw = rr[w]; nw = int(w.sum())
    c0, c1, c2 = int(np.sum(rw == 0)), int(np.sum(rw == 1)), int(np.sum(rw >= 2))
    out = int(np.sum(rr[~w] == 1)); mem = int(isU[lo:hi].sum())
    print(f'[1e{k},1e{k+1}) | {nw/(hi-lo):.5f} | {c0/nw:.4f} / {c1/nw:.4f} / {c2/nw:.4f} | {mem} | {c1} + {out} '
          f'(identity {mem == c1 + out}) | {out/mem:.2%}')

# (3) the sensitivity sweep, exact
top = U[(U >= 10 ** 6) & (U < 10 ** 7)]
ph = m[top].astype(np.float64) / DEN
out0 = int(np.sum(~((3 * m[top] > DEN) & (3 * m[top] < 2 * DEN))))
# a member can change side only if its phase is within n*2e-10 <= 2e-3 of 1/3 or 2/3; take a margin
near = top[(np.abs(ph - 1 / 3) < 2.5e-3) | (np.abs(ph - 2 / 3) < 2.5e-3)]
far_out = out0 - int(np.sum([not (Fraction(1, 3) < Fraction(int(n) * NUM, DEN) % 1 < Fraction(2, 3)) for n in near]))
th12 = Fraction(NUM, DEN)
lo_t, hi_t = th12 - DELTA, th12 + DELTA


def outside(n, th):
    x = (n * th) % 1
    return not (Fraction(1, 3) < x < Fraction(2, 3))


events = []  # (theta at which member n's phase hits a boundary)
for n in near.tolist():
    for b in (Fraction(1, 3), Fraction(2, 3)):
        # n*th = j + b  =>  th = (j + b)/n ; j near n*th12 - b
        j0 = math.floor(n * th12 - b)
        for j in (j0 - 1, j0, j0 + 1, j0 + 2):
            t = (j + b) / n
            if lo_t <= t <= hi_t:
                events.append((t, n))
events.sort()
pts = [lo_t] + [e[0] for e in events] + [hi_t]
best_min, best_max = None, None
cur_lo = None
# evaluate the count just after each event (and at the ends) exactly: piecewise constant between events
nearl = near.tolist()


def count_at(th):
    return far_out + sum(outside(n, th) for n in nearl)


vals = []
for i in range(len(pts) - 1):
    a, b = pts[i], pts[i + 1]
    for th in (a, (a + b) / 2):      # at the event itself and inside the open interval after it
        vals.append((count_at(th), th))
vals.append((count_at(hi_t), hi_t))
cmin = min(vals); cmax = max(vals)
print('members of [1e6,1e7): %d; outside the open middle third at theta12: %d' % (top.size, out0))
print('near-boundary members examined exactly: %d; crossing events in the interval: %d' % (len(nearl), len(events)))
print('over theta12 +- 2e-10: min %d at theta12%+.3e, max %d at theta12%+.3e; at theta12 %d'
      % (cmin[0], float(cmin[1] - th12), cmax[0], float(cmax[1] - th12), count_at(th12)))
for d in (-2, -1, -0.5, 0, 0.5, 1, 2):
    th = th12 + Fraction(d) * Fraction(1, 10 ** 10)
    print('  theta12 %+.1fe-10: outside %d' % (d, count_at(th)))
th_st = Fraction(2.5714474995 / (2 * math.pi))
assert abs(th_st - th12) < Fraction(24, 10 ** 11), 'theta_St outside the exactly examined interval'
print("at Steinerberger's printed alpha (theta = 2.5714474995/(2 pi) in double): outside %d; theta_St - theta12 = %+.3e"
      % (count_at(th_st), float(th_st - th12)))
