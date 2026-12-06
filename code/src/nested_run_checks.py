"""Checks every certificate in out/certs.json by the lemma (nested_check.py), with REDs:
 red1 drop max(E); red2 add the first class off R; red3 drop R's first class;
 red4 R shifted by +1; red5 zero-information arm: random R of the same size (seed s).
Also compares A_cert with nested_gen.c's file on [1, N). Writes out/checks.tsv."""
import json, numpy as np, sys
from nested_check import check
CF = sys.argv[1] if len(sys.argv) > 1 else 'out/certs.json'
C = json.load(open(CF)); rows = []
for s in sorted(C, key=int):
    c = C[s]; s_ = int(s); P, n0, R, E = c['P'], c['n0'], c['R'], c['E']
    ok, why = check(s_, P, n0, R, E)
    off = [x for x in range(P) if x not in set(R)]
    rng = np.random.default_rng(s_)
    reds = {'red1': (s_, P, n0, R, E[:-1]),
            'red2': (s_, P, n0, R + [off[0]], E),
            'red3': (s_, P, n0, R[1:], E),
            'red4': (s_, P, n0, [(x + 1) % P for x in R], E),
            'red5': (s_, P, n0, sorted(rng.choice(P, len(R), replace=False).tolist()), E)}
    redres = {k: check(*v)[0] for k, v in reds.items()}
    m = np.fromfile(f'out/s{s}.bin', dtype=np.uint8); N = len(m)
    inR = np.zeros(P, bool); inR[R] = True
    ac = np.zeros(N, np.uint8); ac[E] = 1; t = np.arange(n0, N); ac[t[inR[t % P]]] = 1
    same = bool(np.array_equal(ac, m))
    rows.append((s_, ok, why, same, N, redres))
    print(s_, 'LEMMA', ok, why, '| gen==cert to', N, same, '| REDs pass (must be all False):', [k for k, v in redres.items() if v], flush=True)
with open(CF.replace('certs', 'checks').replace('.json', '.tsv'), 'w') as f:
    f.write('s\tlemma_ok\tNstar\tgen_eq_cert\tN\tred_passed\n')
    for s_, ok, why, same, N, rr in rows:
        f.write(f"{s_}\t{ok}\t{why}\t{same}\t{N}\t{','.join(k for k,v in rr.items() if v) or 'none'}\n")
