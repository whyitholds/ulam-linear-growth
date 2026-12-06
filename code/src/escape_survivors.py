# survivors.py — the escape PRECURSOR on worlds still on the curve: at octaves j, the largest |S(theta)|/K over the band
# theta in [0.7/L, 1.1/L] (every escaper's line sat at 1/theta = 1.05-1.14 L) and over the whole [64/W, 1/2]; z = A*sqrt(K).
# Grid spacing 1/(2W) by shifted folds mod 2^18 (anat.py's reader). Rayleigh noise: max z over the band ~3.3 (L=8000) / ~3.1 (L=2000),
# over the whole range ~4.5. usage: python3 survivors.py TAG L j [j ...]
import sys, numpy as np
tag, L = sys.argv[1], int(sys.argv[2]); js = [int(a) for a in sys.argv[3:]]
M = np.fromfile('dump/%s.u32' % tag, dtype=np.uint32).astype(np.int64)
for j in js:
    lo = 1 << j; x = M[(M > lo) & (M <= 2 * lo)] - lo - 1; K = len(x); W = lo
    G = 1 << 18; R = (2 * W) // G; xg = x % G; w = np.ones(K, dtype=np.complex128); step = np.exp(2j * np.pi * x / (G * R)); k = np.arange(G)
    bb = gb = 0.0; bth = gth = 0.0
    for s in range(R):
        H = np.bincount(xg, weights=w.real, minlength=G) + 1j * np.bincount(xg, weights=w.imag, minlength=G)
        Sv = np.abs(np.fft.ifft(H)) * G; th = k / G + s / (G * R)
        ok = (th >= 64.0 / W) & (th <= 0.5); i = np.argmax(np.where(ok, Sv, 0))
        if Sv[i] > gb: gb, gth = Sv[i], th[i]
        band = (th >= 0.7 / L) & (th <= 1.1 / L)
        if band.any():
            i = np.argmax(np.where(band, Sv, 0))
            if Sv[i] > bb: bb, bth = Sv[i], th[i]
        w *= step
    print('%s j=%d K=%d | band max A=%.4f z=%.2f @1/theta=%.1f | global max A=%.4f z=%.2f @theta=%.6f' % (tag, j, K, bb / K, bb / np.sqrt(K), 1 / bth if bth else 0, gb / K, gb / np.sqrt(K), gth), flush=True)
