# line.py — refine the top line of one world at octave j around theta0 (from anat.py), then:
#   amplitude |S|/K; the share of members whose phase theta*m mod 1 falls in the densest quarter-arc (uniform: 0.25);
#   exact-period test at the continued-fraction convergent denominators P of theta* (P <= 2^22):
#   share of members m in the octave with m+P a member (exact period on the octave = 1.0).
# usage: python3 line.py TAG j theta0 [j theta0 ...]
import sys, numpy as np
from fractions import Fraction
tag = sys.argv[1]; M = np.fromfile('dump/%s.u32' % tag, dtype=np.uint32).astype(np.int64); Ms = set()
NB = 1 << 30; bits = np.zeros((NB >> 3) + 2, dtype=np.uint8); np.bitwise_or.at(bits, M >> 3, (1 << (M & 7)).astype(np.uint8))
def ismem(x): x = x[x <= NB]; return (bits[x >> 3] >> (x & 7)) & 1
def S(x, th):
    out = np.zeros(len(th))
    for i in range(0, len(th), 8):
        t = th[i:i + 8, None]; out[i:i + 8] = np.abs(np.exp(2j * np.pi * (t * x[None, :] % 1.0)).sum(1))
    return out
a = sys.argv[2:]
for j, th0 in zip(a[0::2], a[1::2]):
    j = int(j); th0 = float(th0); lo, hi = 1 << j, 1 << (j + 1); x = M[(M > lo) & (M <= hi)]; K = len(x)
    xr = x - lo; c = th0; span = 2e-6
    for it in range(4):
        th = c + np.linspace(-span, span, 161); v = S(xr, th); c = th[np.argmax(v)]; span /= 40
    amp = v.max() / K
    ph = (c * x) % 1.0; h = np.histogram(ph, 400, (0, 1))[0]; hh = np.concatenate([h, h]); q = np.convolve(hh, np.ones(100), 'valid')[:400].max() / K
    cf = []; f = Fraction(c).limit_denominator(1 << 22)
    # convergents of c
    r = c; p0, q0, p1, q1 = 0, 1, 1, 0; dens = []
    for _ in range(20):
        ai = int(np.floor(r)); p0, q0, p1, q1 = p1, q1, ai * p1 + p0, ai * q1 + q0
        if q1 > (1 << 22): break
        if q1 > 1: dens.append(q1)
        if r - ai < 1e-12: break
        r = 1 / (r - ai)
    tests = ' '.join('P=%d:%.3f' % (P, ismem(x + P).mean()) for P in dens[:8])
    print('%s j=%d K=%d theta*=%.12f 1/theta*=%.4f amp=%.4f quarter-arc share=%.3f | m+P member share at convergents: %s' % (tag, j, K, c, 1 / c, amp, q, tests), flush=True)
