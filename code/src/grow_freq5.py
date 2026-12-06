# usage: python3 grow_freq5.py DUMP24.u32 FREQ5.json   (the members <= 2^24 of the world L = 2000, p = 0.6, seed 2000601; writes FREQ5.json)
import sys
import numpy as np, json
N = 1 << 24; LO = 1 << 23
mem = np.fromfile(sys.argv[1], dtype=np.uint32).astype(np.int64)
el = mem[(mem > LO) & (mem <= N)]            # octave (2^23, 2^24]
print('elements', len(el))
def best(x, floor=0.0):
    ind = np.zeros(N, np.float64); ind[x % N] = 1.0       # x==N maps to 0: fine (phase of N*theta handled below)
    # note x in (2^23, 2^24]; the single x == 2^24 (if any) shifted to index 0 -> use exact refine afterwards
    F = np.abs(np.fft.rfft(ind))[1:] / len(x)             # theta_k = k/2^24, k = 1..2^23 (theta up to 1/2)
    th = np.arange(1, len(F) + 1) / N
    out = {}
    for name, fl in (('all', 0.0), ('theta>=1e-3', 1e-3)):
        msk = th >= fl; i = np.argmax(np.where(msk, F, -1)); out[name] = (i, th[i], F[i])
    # refine around the top (all) and around floor-restricted top, directly
    res = {}
    for name, (i, t0, f0) in out.items():
        g = np.linspace(t0 - 1.0 / N, t0 + 1.0 / N, 4001)
        g = g[(g > 0) & (g <= 0.5)]
        v = np.array([abs(np.exp(2j * np.pi * ((x.astype(np.float64) * 0 + x) * t % 1.0)).sum()) / len(x) for t in g]) if False else None
        best_v, best_t = -1, None
        for t in g:
            ph = np.mod(x.astype(np.float64) * t, 1.0)       # exact enough (x < 2^24, t double)
            s = abs(np.exp(2j * np.pi * ph).sum()) / len(x)
            if s > best_v: best_v, best_t = s, t
        res[name] = (best_t, best_v, f0)
    return res, F, th
res, F, th = best(el)
rng = np.random.default_rng(20260312)
ctl = np.sort(rng.choice(np.arange(LO + 1, N + 1), size=len(el), replace=False))
resc, Fc, _ = best(ctl)
print('sequence', res); print('control', resc)
# density within known answer
print('count in octave', len(el), 'known 6162')
# scatter of F near low theta for the sequence
for t in (2**-24, 2**-23, 1e-6, 1e-5, 1e-4, 1e-3):
    k = int(round(t * N)); print('F at theta', t, 'seq', F[k-1], 'ctl', Fc[k-1])
json.dump({'seq': {k: list(map(float, v)) for k, v in res.items()}, 'ctl': {k: list(map(float, v)) for k, v in resc.items()}, 'count': int(len(el)),
           'top5_seq': [(float(th[i]), float(F[i])) for i in np.argsort(F)[-5:][::-1]]}, open(sys.argv[2], 'w'), indent=1)
print('top5 seq', [(float(th[i]), float(F[i])) for i in np.argsort(F)[-5:][::-1]])
