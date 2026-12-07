# Runs a roster of recursions with prefix_model (model_set.c plus the basis kinds u:a:b:K and q:L:K:seed) and reads each with the reader
# of rfs_read_sets.py / rline_read_rec.py: strongest theta in [8/W, 1/2] of |sum p(n) e^{2 pi i theta n}| / sum p(n), grid 1/(4W), 5 shuffled
# controls; CURVE = both last doublings within 10% of the decreasing curve (the octaves of p(1) = p(2) = 1, data/closure/out26.txt),
# FLAT = last doubling factor > 0.9, OTHER = the rest; LINE = strength > 3 x the largest control.
# usage (from the work folder, with ./prefix_model compiled):
#   python3 -I prefix_roster.py ROSTER OUT.jsonl [PROCESSES] [CE]
# ROSTER: lines  name basis ce line  (# = comment). CE, when given, replaces every ce (23 = height 2^22 only). Heights read: 22 and ce-1.
# No term list is written: the prefix is generated inside prefix_model; only the window of p(n) is dumped (and deleted after reading).
import sys, os, json, subprocess, numpy as np
from concurrent.futures import ThreadPoolExecutor
jobs = [l.split() for l in open(sys.argv[1]) if l.strip() and not l.startswith('#')]
outf = sys.argv[2]; T = int(sys.argv[3]) if len(sys.argv) > 3 else 3; CE = int(sys.argv[4]) if len(sys.argv) > 4 else None
def octs(t): return {int(l.split()[1]): float(l.split()[2]) for l in t.splitlines() if l.startswith('oct ')}
k2 = octs(open(os.path.join(os.environ.get('DR', 'data'), 'closure', 'out26.txt')).read()); cur = {j: v / 2**j for j, v in k2.items()}
def top(x):
    W = len(x); F = np.abs(np.fft.rfft(x, 4 * W)); th = np.arange(len(F)) / (4 * W); ok = (th >= 8.0 / W) & (th <= 0.5)
    G = np.where(ok, F, 0); k = int(np.argmax(G)); s = x.sum(); idx = np.argsort(-G)[:3000]; pk = []
    for i in idx:
        if all(abs(int(i) - q) > 200 for q, _ in pk): pk.append((int(i), float(F[i] / s)))
        if len(pk) == 3: break
    return float(th[k]), float(F[k] / s), [(float(th[i]), v) for i, v in pk]
def cls(d, j):
    if d[j] <= 0 or d[j-1] <= 0 or d[j] < 1e-6: return 'DIES'
    if all(abs(d[i] / cur[i] - 1) <= 0.10 for i in (j - 1, j)): return 'CURVE'
    return 'FLAT' if d[j] / d[j-1] > 0.9 else 'OTHER'
def one(job):
    name, basis, ce, line = job[0], job[1], int(job[2]), float(job[3])
    if CE: ce = CE
    lo = 2**21; hi = 2**(ce - 1)
    env = dict(os.environ, DUMPF=f'{name}.p', DUMPLO=str(lo), DUMPHI=str(hi))
    r = subprocess.run(['nice', '-n', '10', './prefix_model', '1', basis, '0', str(ce)], capture_output=True, text=True, env=env)
    open(f'{name}.out', 'w').write(r.stdout)
    o = octs(r.stdout); d = {j: v / 2**j for j, v in o.items()}
    p = np.fromfile(f'{name}.p', dtype=np.float64); os.remove(f'{name}.p')
    rng = np.random.default_rng(20261207)
    res = dict(name=name, basis=basis, ce=ce, seq_line=line, stderr=r.stderr.strip())
    for H in sorted({22, ce - 1}):
        j = H - 1  # last doubling: octave j = (2^j, 2^H]
        x = p[(2**j - lo):(2**H - lo)]; assert len(x) == 2**j and abs(x.sum() - o[j]) < 1e-3 * max(o[j], 1)
        th, sg, pk = top(x); ctl = max(top(rng.permutation(x))[1] for _ in range(5))
        res[f'H{H}'] = dict(density=d[j], ratio=d[j] / d[j-1], ratio_prev=d[j-1] / d[j-2], cls=cls(d, j), theta=th, strength=sg, ctl=ctl,
                            line=bool(sg > 3 * ctl), dist=(abs(th - line) if line else None), peaks=pk, sum_window=float(o[j]))
    res['dens'] = {j: d[j] for j in sorted(d) if j >= 14}
    return res
with ThreadPoolExecutor(T) as ex, open(outf, 'a') as fo:
    for res in ex.map(one, jobs):
        fo.write(json.dumps(res) + '\n'); fo.flush()
        print(res['name'], {h: (res[h]['cls'], round(res[h]['ratio'], 3), round(res[h]['theta'], 6), round(res[h]['strength'], 3), round(res[h]['ctl'], 3)) for h in res if h.startswith('H')}, flush=True)
