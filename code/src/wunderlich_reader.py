# Reads a run of the recursion by the growth note's criterion (the conventions of prefix_roster.py):
#  fate on the last two doublings: DIES (d < 1e-6), CURVE (both densities within 10 % of the k:2 curve), FLAT (last factor > 0.9), else OTHER;
#  frequency: strongest theta in [8/W, 1/2] of |sum p(n) e(theta n)| / sum p(n) on (N/2, N], grid 1/(4W), W = N/2;
#  five shuffles of p over the window as controls (rng seed 20261204, as the note); LINE if strength > 3 x the largest control.
# The p(n) window is dumped by wunderlich_wrec into $ULAM_WORK/wunderlich/work/ and deleted after reading.
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from wunderlich_common import run
OUT = os.path.join(os.environ.get('ULAM_WORK', '.'), 'wunderlich'); os.makedirs(os.path.join(OUT, 'work'), exist_ok=True)
LINES = {'U12': 0.409258580317, 'U13': 0.4509649, 'U23': 0.1854174}
_curve = {}

def curve(form):   # the decreasing curve: the k:2 start (p(1) = p(2) = 1), same form, to 2^22, densities per doubling (cached in out/)
    if form not in _curve:
        cf = os.path.join(OUT, f'curve_{form}.json')
        if not os.path.exists(cf):
            d, _ = run(1 << 22, 2, 'ulam', 1, 2, flags=(['-v1'] if form == 'diag' else []))
            json.dump({j: v / 2**j for j, v in d['oct'].items()}, open(cf, 'w'))
        _curve[form] = {int(j): v for j, v in json.load(open(cf)).items()}
    return _curve[form]

def top(x):
    W = len(x); F = np.abs(np.fft.rfft(x, 4 * W)); th = np.arange(len(F)) / (4 * W); ok = (th >= 8.0 / W) & (th <= 0.5)
    G = np.where(ok, F, 0); k = int(np.argmax(G)); s = x.sum()
    # parabolic refinement of the peak on log|F| (for one more digit than the grid)
    ref = th[k]
    if 0 < k < len(F) - 1 and F[k - 1] > 0 and F[k + 1] > 0:
        a, b, c = np.log(F[k - 1]), np.log(F[k]), np.log(F[k + 1]); den = a - 2 * b + c
        if den != 0: ref = (k + 0.5 * (a - c) / den) / (4 * W)
    return float(th[k]), float(ref), float(F[k] / s)

def read(tag, N, M, start, form='printed', line='U12', L=None, extra_flags=()):
    flags = list(extra_flags) + (['-v1'] if form == 'diag' else [])
    dump = os.path.join(OUT, 'work', f'{tag}_{N}.bin')
    d, raw = run(N, M, *start, flags=flags, dump=dump)
    x = np.fromfile(dump, dtype=np.float64); os.remove(dump); assert len(x) == N // 2
    j = N.bit_length() - 2           # last doubling (2^j, 2^{j+1}] = (N/2, N]
    dd = {i: v / 2**i for i, v in d['oct'].items()}; cur = curve(form)
    assert abs(x.sum() - d['oct'][j]) < 1e-6 * max(1, d['oct'][j]) + 1e-5
    if dd[j] < 1e-6: cls = 'DIES'
    elif all(abs(dd[i] / cur[i] - 1) <= 0.10 for i in (j - 1, j)): cls = 'CURVE'
    else: cls = 'FLAT' if dd[j] / dd[j - 1] > 0.9 else 'OTHER'
    th, thr, st = top(x)
    rng = np.random.default_rng(20261204); ctl = max(top(rng.permutation(x))[2] for _ in range(5))
    L = L or M; ln = LINES.get(line)
    r = dict(tag=tag, N=N, M=M, start=list(start), form=form, cls=cls, d=dd[j], d_prev=dd[j - 1], ratio=dd[j] / dd[j - 1],
             curve_d=cur[j], d_over_curve=dd[j] / cur[j], theta=th, theta_ref=thr, strength=st, ctl=ctl, is_line=st > 3 * ctl,
             line=line, dist=(abs(thr - ln) if ln else None), distL=(abs(thr - ln) * L if ln else None), L=L,
             p5000=d.get('p5000'), S=d.get('S'))
    return r

def job(a): return read(**a)

if __name__ == '__main__':
    curve('printed'); curve('diag')
    from concurrent.futures import ProcessPoolExecutor
    roster = json.load(open(sys.argv[1])); outf = sys.argv[2]
    with ProcessPoolExecutor(max_workers=3) as ex, open(outf, 'a') as f:
        for r in ex.map(job, roster):
            f.write(json.dumps(r) + '\n'); f.flush()
            print(f"{r['tag']:14s} {r['form']:7s} 2^{r['N'].bit_length()-1} {r['cls']:6s} ratio {r['ratio']:.4f} d {r['d']:.4e} (d/curve {r['d_over_curve']:.3f})"
                  f" theta {r['theta_ref']:.7f} str {r['strength']:.3f} ctl {r['ctl']:.3f} line {r['is_line']}"
                  + (f" dist {r['dist']:.2e} xL {r['distL']:.3g}" if r['dist'] is not None else ''), flush=True)
