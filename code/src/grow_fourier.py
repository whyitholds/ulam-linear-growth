# line and residue reader for the late members of one window (lo, hi]; beside it the SHUFFLED-PHASE ARM:
# the same count of integers drawn uniformly (no replacement) from (lo, hi], read the same way.
# line: max over theta in [8/W, 1/2] of |sum exp(2 pi i theta m)| / count, theta on a grid 1/(4W) (zero-padded FFT);
#       the top theta is tested for a rational a/q, q <= 64, within 1/W.
# residues: for q = 2..64, total-variation distance of the class distribution from uniform; the max and its q.
# usage: python3 fourier.py members.bin lo hi seed
import sys, numpy as np
from fractions import Fraction
f, lo, hi, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
W = hi - lo
def read(m):
    x = np.zeros(4 * W); x[m - lo - 1] = 1
    F = np.abs(np.fft.rfft(x)) / len(m); th = np.arange(len(F)) / (4 * W)
    ok = th >= 8.0 / W; k = np.argmax(np.where(ok, F, 0)); t = th[k]
    fr = Fraction(t).limit_denominator(64); rat = abs(float(fr) - t) < 1.0 / W
    tv = []
    for q in range(2, 65):
        cnt = np.bincount(m % q, minlength=q) / len(m); tv.append((0.5 * np.abs(cnt - 1 / q).sum(), q, int((cnt == 0).sum())))
    tvm = max(tv)
    return F[k], t, (str(fr) if rat else 'irrational-looking'), tvm
m = np.fromfile(f, dtype=np.uint32).astype(np.int64)
rng = np.random.default_rng(seed); arm = lo + 1 + rng.choice(W, size=len(m), replace=False)
a = read(m); b = read(arm)
print('fourier count %d window %d %d | top line %.4f at theta %.7f (%s) | top residue TV %.4f at q=%d empty %d | ARM line %.4f TV %.4f at q=%d'
      % (len(m), lo, hi, a[0], a[1], a[2], a[3][0], a[3][1], a[3][2], b[0], b[3][0], b[3][1]))
