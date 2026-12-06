# period.py — for each escaper: theta* from anat/<tag>.onset.txt; on its top complete octave: the share of members in the
# densest quarter-arc of theta*m mod 1 (uniform 0.25), and the EXACT-PERIOD test at the convergent denominators P <= 2^22
# of theta* and at P = 1..4096 (best P): share of members m with m+P a member (an exact period gives 1.000).
import sys, re, glob, numpy as np
for f in sorted(glob.glob('anat/*.onset.txt')):
    tag = f.split('/')[1][:-10]; t = open(f).read(); c = float(re.search(r'theta\*=([\d.]+)', t)[1])
    M = np.fromfile('dump/%s.u32' % tag, dtype=np.uint32).astype(np.int64); top = int(M[-1])
    j = max(jj for jj in range(13, 30) if (1 << (jj + 1)) <= top + (1 << jj) // 1000 + 1)
    x = M[(M > (1 << j)) & (M <= (2 << j))]; Ms = np.zeros(int(M[-1]) + (1 << 23), dtype=bool); Ms[M] = True
    ph = (c * x) % 1.0; h = np.histogram(ph, 400, (0, 1))[0]; hh = np.concatenate([h, h]); q = np.convolve(hh, np.ones(100), 'valid')[:400].max() / len(x)
    r = c; p0, q0, p1, q1 = 0, 1, 1, 0; dens = []
    for _ in range(25):
        ai = int(np.floor(r)); p0, q0, p1, q1 = p1, q1, ai * p1 + p0, ai * q1 + q0
        if q1 > (1 << 22): break
        if q1 > 1: dens.append(q1)
        r = 1 / (r - ai)
    xs = x[x + (1 << 22) <= Ms.size - 1]
    conv = ' '.join('%d:%.3f' % (P, Ms[xs + P].mean()) for P in dens)
    sm = np.array([Ms[xs + P].mean() for P in range(1, 4097)]); bP = int(np.argmax(sm)) + 1
    print('%s j=%d K=%d theta*=%.12f quarter-arc %.3f | convergents %s | best P<=4096: %d (%.4f)' % (tag, j, len(x), c, q, conv, bP, sm[bP - 1]))
