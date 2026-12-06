# anat.py — the anatomy of one world at chosen octaves (2^j, 2^(j+1)], from its member dump (uint32, ascending).
# usage: python3 anat.py TAG L j1 j2 ... [--period]
#  parents : 1000 members sampled evenly; the unique pair a<b, a+b=n, both members; share with a <= L (basis parent),
#            mean a/n and b/n.  (count != 1 -> 'bad', a generator check: must be 0)
#  pairs r : 2000 uniform integers of the octave; r(n) = #{a<b members, a+b=n}; mean, var on the non-members.
#  TOP LINE: max over theta in [64/W, 1/2] of |sum_m e^{2 pi i theta m}|/K over the K members of the octave, W = 2^j,
#            exact on a grid of spacing 1/(2W) (shifted folds mod G = 2^18); and the SHUFFLED ARM: K distinct uniform
#            integers of the same octave, the same reader (keeps: the count and the octave; not any arrangement).
#  --period: on the last 2^22 integers of the run, the lag P <= 2^21 with the most coincidences m, m+P both members
#            (FFT autocorrelation), and the share of members m in the window's first half with m+P a member.
import sys, numpy as np
tag, L = sys.argv[1], int(sys.argv[2]); js = [int(a) for a in sys.argv[3:] if not a.startswith('--')]
M = np.fromfile('dump/%s.u32' % tag, dtype=np.uint32).astype(np.int64)
top = int(M[-1]); NB = 1 << 30
bits = np.zeros((NB >> 3) + 2, dtype=np.uint8); np.bitwise_or.at(bits, M >> 3, (1 << (M & 7)).astype(np.uint8))
def ismem(x): return (bits[x >> 3] >> (x & 7)) & 1
rng = np.random.default_rng(12345)
def topline(x, W):
    # x: offsets in [0, W); returns (max |S|/K, theta at max) over theta in [64/W, 1/2], grid spacing 1/(2W)
    K = len(x); G = min(1 << 18, 2 * W); R = max(1, (2 * W) // G); xg = x % G
    w = np.ones(K, dtype=np.complex128); step = np.exp(2j * np.pi * x / (G * R))
    best, bth = 0.0, 0.0
    k = np.arange(G)
    for s in range(R):
        H = np.bincount(xg, weights=w.real, minlength=G) + 1j * np.bincount(xg, weights=w.imag, minlength=G)
        S = np.abs(np.fft.ifft(H)) * G
        th = k / G + s / (G * R)
        ok = (th >= 64.0 / W) & (th <= 0.5)
        i = np.argmax(np.where(ok, S, 0)); 
        if S[i] > best and ok[i]: best, bth = S[i], th[i]
        w *= step
    return best / K, bth
for j in js:
    lo, hi = 1 << j, 1 << (j + 1)
    if hi > top + 1 and hi > NB: continue
    oc = M[(M > lo) & (M <= hi)]; K = len(oc); W = lo
    # parents
    idx = np.linspace(0, K - 1, min(1000, K)).astype(int); nb = bad = 0; af = []; bf = []
    for n in oc[idx]:
        a = M[2 * M < n]
        b = n - a; hit = ismem(b).astype(bool); c = hit.sum()
        if c != 1: bad += 1; continue
        A = a[hit][0]; nb += A <= L; af.append(A / n); bf.append((n - A) / n)
    S = len(idx) - bad
    # pair counts on non-members
    ns = rng.integers(lo + 1, hi + 1, 2000); rs = []
    for n in ns:
        if ismem(n): continue
        a = M[2 * M < n]; rs.append(int(ismem(n - a).sum()))
    rs = np.array(rs)
    tl, th = topline(oc - lo - 1, W)
    sh = np.unique(rng.integers(0, W, int(K * 1.05)))[:K]; rng.shuffle(sh); sh = np.sort(sh[:K])
    ts, ths = topline(sh, W)
    print('%s j=%d K=%d d=%.3e | basis_parent %.3f a/n %.3f b/n %.3f bad %d | r_nonmem mean %.2f var %.2f P(r=1)~%.2e | TOP %.4f @theta %.10f (1/theta %.2f)  SHUF %.4f @%.6f  ratio %.2f'
          % (tag, j, K, K / W, nb / max(S, 1), np.mean(af), np.mean(bf), bad, rs.mean(), rs.var(), rs.mean() * np.exp(-rs.mean()), tl, th, 1/th, ts, ths, tl / ts), flush=True)
if '--period' in sys.argv:
    hiw = min(top, NB); low = hiw - (1 << 22); seg = M[(M > low) & (M <= hiw)] - low - 1
    ind = np.zeros(1 << 23); ind[seg] = 1
    F = np.fft.rfft(ind); ac = np.fft.irfft(F * np.conj(F), 1 << 23)[: (1 << 21) + 1]
    ac[:1] = 0; P = int(np.argmax(np.round(ac))); first = seg[seg < (1 << 21)]
    share = ismem(first + low + 1 + P).mean()
    order = np.argsort(-ac)[:5]
    print('%s PERIOD window (%d,%d] members %d: best lag P=%d coincidences %d share(m+P member | m in first half) %.4f; top lags %s'
          % (tag, low, hiw, len(seg), P, round(ac[P]), share, ' '.join('%d:%d' % (o, round(ac[o])) for o in order)))
