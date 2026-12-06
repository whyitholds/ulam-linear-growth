# fate of every world: the reference curve U_j = median over the L=2000 decaying worlds (coincide.py's list);
# 'on' at height j = within 5% of U_j. A world is ON-CURVE-AT-TOP, ESCAPED (on at some j, off and above by the top),
# or PLATEAU (never on; its top two alphas within 0.02 of 1). Heights reached are printed (dense worlds are time-capped).
import glob, re, sys, statistics as st
from grow_read import read, dens, alpha
D = {f: dens(read(f)[1], 11) for f in glob.glob('out/w_*.txt') + ['out/t_p06.txt']}
ref = [f for f in D if ('L2000' in f or 't_p06' in f) and 28 in D[f] and D[f][28] < 1.5e-4]
U = {j: st.median(D[f][j] for f in ref) for j in range(19, 29)}
U[29] = D['out/t_p06.txt'][29]
from collections import defaultdict
tab = defaultdict(list)
for f, d in D.items():
    if f == 'out/t_p06.txt': key = (2000, 0.6)
    else:
        m = re.match(r'out/w_L(\d+)_p([\d.]+)_b(\d)', f); key = (int(m[1]), float(m[2]))
    top = max(d); on = [j for j in U if j in d and abs(d[j] / U[j] - 1) < 0.05]
    if on and top in on: fate = 'curve'
    elif on: fate = 'escaped@%d' % (max(on) + 1)
    else: fate = 'plateau'
    tab[key].append('%s(top%d,%.2e)' % (fate, top, d[top]))
for k in sorted(tab): print(k, ' '.join(tab[k]))
print('U_j:', ' '.join('%d:%.4e' % (j, U[j]) for j in sorted(U)))
print('U_j to five digits:', ' '.join('%d:%.5e' % (j, U[j]) for j in sorted(U)))
print('-- on-curve octaves (within 5%) of the non-curve-at-top worlds that touched it:')
for f, d in sorted(D.items()):
    on = [j for j in U if j in d and abs(d[j] / U[j] - 1) < 0.05]
    top = max(d)
    if on and top not in on: print(f, 'on', on, 'top', top, 'd_top/U-ish', ' '.join('%d:%.2e' % (j, d[j]) for j in sorted(d) if j >= min(on) - 1))
