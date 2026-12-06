# onset.py — (i) refine theta* on the escaper's octave jref around theta0 with a first grid of spacing 1/(4W) over +-1.5e-6;
# (ii) the line's amplitude A_j = max |S(theta)|/K over theta in theta* +- 2/W_j (spacing 1/(4W_j)) for every octave j = 13..top,
#      for the escaper and for its decaying sibling(s) at the SAME theta* (the control: no line expected), printed as A and A*sqrt(K)
#      (a random set gives A*sqrt(K) of order 1-2.5 at this small search).
# usage: python3 onset.py ESC L jref theta0 SIB [SIB ...]
import sys, numpy as np
esc, L, jref, th0 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]); sibs = sys.argv[5:]
def load(t): return np.fromfile('dump/%s.u32' % t, dtype=np.uint32).astype(np.int64)
def S(x, th):
    out = np.zeros(len(th))
    for i in range(0, len(th), 16):
        t = th[i:i + 16, None]; out[i:i + 16] = np.abs(np.exp(2j * np.pi * ((t * x[None, :]) % 1.0)).sum(1))
    return out
def octv(M, j): lo = 1 << j; return M[(M > lo) & (M <= 2 * lo)] - lo
ME = load(esc); x = octv(ME, jref); W = 1 << jref
th = th0 + np.arange(-1.5e-6, 1.5e-6, 1 / (4 * W)); v = S(x, th); c = th[np.argmax(v)]
for sp in (1 / (4 * W), 1 / (40 * W)):
    th = c + np.linspace(-sp, sp, 41); v = S(x, th); c = th[np.argmax(v)]
print('%s jref=%d theta*=%.13f 1/theta*=%.5f amp=%.4f' % (esc, jref, c, 1 / c, v.max() / len(x)), flush=True)
worlds = [(esc, ME)] + [(s, load(s)) for s in sibs]
for j in range(13, 30):
    row = []
    for t, M in worlds:
        if M[-1] < (1 << (j + 1)) - 1 and (1 << (j + 1)) <= M[-1] * 1.0: pass
        if (1 << (j + 1)) > M[-1] + (1 << j) // 1000 + 1: row.append('%s:-' % t[2:]); continue
        y = octv(M, j); K = len(y); Wj = 1 << j
        th = c + np.arange(-2.0 / Wj, 2.0 / Wj + 1e-18, 1 / (4 * Wj)); a = S(y, th).max() / K
        row.append('%s A=%.3f z=%.1f' % (t[2:], a, a * np.sqrt(K)))
    print('j=%d  ' % j + '  |  '.join(row), flush=True)
