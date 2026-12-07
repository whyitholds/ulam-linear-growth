# Wunderlich 1971 Table I (printed p. 253, read on the page image img/tableI.png) reproduced under the readings of 'M = 100'
# convention A: p(k) assigned for k <= 100, the recursion from n = 101  (Figs. 1, 3: 'for k <= 100'; (f): sum_{k=1}^{100} p(k) = 26)
# convention B: p(k) assigned for k <= 99,  the recursion from n = 100  (text (a)-(c): 'for n < 100'; Fig. 4: '0 < k < 100')
import sys, os, math, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from wunderlich_common import run
PRINTED = {  # letter: (p(5000), s(5000), S)   -- Table I as printed
    'a': (0.02792, 5.2336, 249.274), 'b': (0.02783, 5.2375, 249.159), 'c': (0.02789, 5.2349, 249.575),
    'd': (0.02791, 5.2338, 249.327), 'e': (0.000000111, 18.95423, 417.737), 'f': (0.02787, 5.2355, 249.706)}
FIG4 = {'f': 0.027874488, 'c': 0.027788759, 'd': 0.027912278}   # Fig. 4's own legend values of p(5000)

def bisect(g, lo, hi, it=200):
    glo = g(lo)
    for _ in range(it):
        mid = (lo + hi) / 2; gm = g(mid)
        if (gm > 0) == (glo > 0): lo, glo = mid, gm
        else: hi = mid
    return (lo + hi) / 2

def p_next(start, M):   # p(M+1) from an assigned start p(1..M), sum to [M/2] = [((M+1)-1)/2]
    s = sum(start[k] * start[M + 1 - k] for k in range(1, M // 2 + 1)); return s * math.exp(-s)

def d_const(M):   # (d): the constant with no jump at the first computed n (the larger root)
    g = lambda c: p_next({k: c for k in range(1, M + 1)}, M) - c
    return bisect(g, 0.15, 0.3)

def f_line(M, cont):   # (f): p = al + be k, sum_{k=1}^{100}(al+be k) = 26, no discontinuity at M+1
    def g(be):
        al = (26 - 5050 * be) / 100; st = {k: al + be * k for k in range(1, M + 1)}
        tgt = al + be * (M + 1) if cont == 'line' else st[M]
        return p_next(st, M) - tgt
    # scan for sign changes
    roots = []; bs = [-0.004 + i * 1e-5 for i in range(801)]
    for x, y in zip(bs, bs[1:]):
        if (g(x) > 0) != (g(y) > 0): roots.append(bisect(g, x, y))
    return [((26 - 5050 * b) / 100, b) for b in roots]

if __name__ == '__main__':
    N = 8192; rows = []
    for conv, M in (('A', 100), ('B', 99)):
        dc = d_const(M); fl = f_line(M, 'line'); ff = f_line(M, 'flat')
        print(f'conv {conv} M={M}: (d) constant {dc:.6f}; (f) line-continuation roots {fl}; (f) flat roots {ff}')
        starts = [('a', ('sqrt',)), ('b0', ('log', 0.0)), ('b1', ('log', 1.0)), ('c', ('const', 0.26)), ('d', ('const', round(dc, 4))),
                  ('d*', ('const', dc)), ('e', ('inv',))]
        starts += [(f'f_line{i}', ('lin', a, b)) for i, (a, b) in enumerate(fl)] + [(f'f_flat{i}', ('lin', a, b)) for i, (a, b) in enumerate(ff)]
        for tag, st in starts:
            d, _ = run(N, M, *st)
            pr = PRINTED[tag[0]]
            rows.append(dict(conv=conv, tag=tag, start=st, p=d['p5000'], s=d['s5000'], S=d['S'], printed=pr))
            print(f'  {tag:8s} p(5000) {d["p5000"]:.9g}  s(5000) {d["s5000"]:.6f}  S {d["S"]:.4f}   | printed {pr[0]:.5g} {pr[1]:.5f} {pr[2]:.3f}'
                  f'   dS {d["S"]-pr[2]:+.3f}  ds {d["s5000"]-pr[1]:+.5f}')
    json.dump(rows, open(os.path.join(os.environ.get('ULAM_WORK', '.'), 'table1_variants.json'), 'w'), indent=1)
