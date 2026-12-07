# The bridge: U(1,2)'s positions below 100 through the growth note's own program (prefix_model, basis u:1:2:26,
# generated inside, never written out), read with the same reader as wunderlich_wrec's runs; compared with wrec in the same frame (start k <= 99,
# M = 99) and in Wunderlich's frame (start k <= 100, M = 100).
import sys, os, json, subprocess, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import wunderlich_reader as reader
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = reader.OUT; MP = os.path.join(os.environ.get('ULAM_BIN', HERE), 'prefix_model')
res = []
for ce in (21, 23):        # model_pref prints oct j for j < ce-1; ce = 21 -> (2^19, 2^20], ce = 23 -> (2^21, 2^22]
    N = 1 << (ce - 1); j = ce - 2; dump = os.path.join(OUT, 'work', f'mp_{ce}.bin')
    env = dict(os.environ, DUMPF=dump, DUMPLO=str(N // 2), DUMPHI=str(N))
    o = subprocess.run(['nice', '-n', '10', MP, '1', 'u:1:2:26', '1', str(ce)], capture_output=True, text=True, env=env, check=True)
    oc = {int(l.split()[1]): float(l.split()[2]) for l in o.stdout.splitlines() if l.startswith('oct ')}
    x = np.fromfile(dump, dtype=np.float64); os.remove(dump); assert abs(x.sum() - oc[j]) < 1e-5 * oc[j]
    dd = {i: v / 2**i for i, v in oc.items()}; cur = reader.curve('printed')
    cls = 'CURVE' if all(abs(dd[i] / cur[i] - 1) <= 0.10 for i in (j - 1, j)) else ('FLAT' if dd[j] / dd[j - 1] > 0.9 else 'OTHER')
    th, thr, st = reader.top(x); rng = np.random.default_rng(20261204); ctl = max(reader.top(rng.permutation(x))[2] for _ in range(5))
    ln = reader.LINES['U12']
    r = dict(prog='model_pref u:1:2:26', N=N, stderr=o.stderr.strip(), cls=cls, d=dd[j], ratio=dd[j] / dd[j - 1], theta=th, theta_ref=thr,
             strength=st, ctl=ctl, dist=abs(thr - ln), distL99=abs(thr - ln) * 99, oct=oc)
    # wrec, same frame (M = 99) and Wunderlich's frame (M = 100): octave sums side by side
    for M in (99, 100):
        d, _ = reader.run(N, M, 'ulam', 1, 2)
        diffs = [abs(d['oct'][i] - oc[i]) for i in oc]
        r[f'wrec_M{M}_max_oct_absdiff'] = max(diffs)
        r[f'wrec_M{M}_oct_equal_6dp'] = sum('%.6f' % d['oct'][i] == '%.6f' % oc[i] for i in oc), len(oc)
    res.append(r)
    print(json.dumps({k: v for k, v in r.items() if k != 'oct'}), flush=True)
json.dump(res, open(os.path.join(OUT, 'bridge.json'), 'w'), indent=1)
