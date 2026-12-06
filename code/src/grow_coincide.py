# coincidence of the decaying curves: worlds whose top complete octave is 28 and whose density there is < 1.5e-4
# (i.e. on the decaying branch at 2^28); per height j, the spread max/min - 1 within each L and across all.
import glob, re, sys
from grow_read import read, dens
W = {}
for f in glob.glob('out/w_*.txt') + ['out/t_p06.txt']:
    h, o = read(f); d = dens(o, 11)
    if 28 in d and d[28] < 1.5e-4: W[f] = d
print('decaying worlds:', len(W)); [print('  ', f) for f in sorted(W)]
for j in range(18, 29):
    vals = {f: W[f][j] for f in W if j in W[f]}
    def spread(fs):
        v = [vals[f] for f in fs]; return (max(v) / min(v) - 1, min(v), max(v)) if v else None
    a = spread(list(vals)); l2 = spread([f for f in vals if 'L2000' in f or 't_p06' in f]); l8 = spread([f for f in vals if 'L8000' in f])
    print('j %2d  all: %.4f [%.3e, %.3e] | L2000: %.4f | L8000: %.4f' % (j, a[0], a[1], a[2], l2[0], l8[0]))
