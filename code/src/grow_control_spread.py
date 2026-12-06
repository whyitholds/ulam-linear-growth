#!/usr/bin/env python3
"""Rule (5)'s spread for figure 5's right panel: the strongest frequency's strength |sum e^{2 pi i theta m}|/count over theta in [1e-3, 1/2]
for the decreasing sequence's terms in (2^23, 2^24], against 20 shuffled draws (the same count of integers uniform in the same octave).
Grid: theta = k / 2^25 (the octave zero-padded four times: a peak of the octave's width 2/2^23 is sampled at least 8 times), then a local refinement around the top."""
import sys, numpy as np
# usage: python3 grow_control_spread.py DUMP24.u32   (the members <= 2^24 of the world L = 2000, p = 0.6, seed 2000601, made by grow; the octave is cut here)
lo, hi = 1 << 23, 1 << 24
m = np.fromfile(sys.argv[1], dtype=np.uint32).astype(np.int64); m = m[(m > lo) & (m <= hi)]
assert m.min() > lo and m.max() <= hi, (m.min(), m.max())
n = m.size; L = hi - lo
def top(x):
    P = 4 * L
    ind = np.zeros(P, dtype=np.float64); ind[x - lo - 1] = 1.0
    F = np.abs(np.fft.rfft(ind)) / x.size
    k = np.arange(F.size); th = k / P
    F[th < 1e-3] = 0.0
    j = int(np.argmax(F)); t0 = j / P
    ts = t0 + np.linspace(-1.0 / P, 1.0 / P, 201)
    v = np.abs(np.exp(2j * np.pi * np.outer(ts, x.astype(np.float64))).sum(axis=1)) / x.size
    i = int(np.argmax(v))
    return ts[i], v[i]
t, s = top(m)
print(f'data: n = {n}, strongest theta = {t:.6f}, strength = {s:.4f}')
rng = np.random.default_rng(20261203)
vals = []
for d in range(20):
    x = np.sort(rng.choice(np.arange(lo + 1, hi + 1), size=n, replace=False))
    vals.append(top(x)[1])
vals = np.array(vals)
print(f'20 shuffled draws: strength mean {vals.mean():.4f}, sd {vals.std(ddof=1):.4f}, min {vals.min():.4f}, max {vals.max():.4f}; '
      f'data rank among 21: {int(np.sum(vals >= s)) + 1} (1 = highest); z = {(s - vals.mean()) / vals.std(ddof=1):.2f}')
