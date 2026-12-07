# engine gate: the online FFT engine against the brute O(N^2) sum, and the k:2 start against the growth note's stored curve
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from wunderlich_common import run
N = 1 << 16
cases = [('const', 0.26), ('inv',), ('ulam', 1, 2), ('ulam', 1, 3), ('ulam', 2, 3), ('rand', 26, 7), ('lin', 0.3, -0.0008), ('log', 1.0)]
worst = 0
for c in cases:
    a, _ = run(N, 100, *c, flags=['-b']); b, _ = run(N, 100, *c)
    keys = [('oct', j) for j in a['oct']] + [('pn', n) for n in a['pn']]
    r = max(abs(a[k][j] - b[k][j] if k == 'oct' else a[k][j][0] - b[k][j][0]) / max(abs(a[k][j] if k == 'oct' else a[k][j][0]), 1e-300) for k, j in keys)
    worst = max(worst, r); print('brute vs fft', c, 'max rel diff %.2e' % r, 'S %.9f %.9f' % (a['S'], b['S']))
print('ENGINE', 'PASS' if worst < 1e-9 else 'FAIL', 'worst %.2e' % worst)
# known answer 2: p(1)=p(2)=1 (U(1,2) below 3), octave sums against the stored k:2 run of the growth note
ref = os.path.join(os.environ['DR'], 'closure', 'out26.txt')
st = {int(l.split()[1]): l.split()[2] for l in open(ref) if l.startswith('oct ')}
d, _ = run(1 << 22, 2, 'ulam', 1, 2)
eq = [j for j in d['oct'] if '%.6f' % d['oct'][j] == st[j]]
print('k:2 octaves 0..21 equal to 6 decimals:', len(eq), 'of', len(d['oct']), 'PASS' if len(eq) == len(d['oct']) else 'FAIL',
      '| d21 = %.4e, factor 21/20 = %.4f' % (d['oct'][21] / 2**21, d['oct'][21] / d['oct'][20] / 2))
