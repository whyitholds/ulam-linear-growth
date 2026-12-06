# plant_numbers.py -- NEW in the package (not a program of the source runs): the numbers that Section 4 of the note reads off the
# outputs of the tilted-initial-set runs by hand (the counts of Tables 4 and 5, the ranges and the medians of the text), computed
# from those outputs. It reads only output files; it computes nothing about the sequences themselves.
#   python3 plant_numbers.py table4 JOBS ANALYSIS OWN_COLS OCTDIR   (Table 4: jobs list, analyze.py's output, own.py's own_cols.txt,
#                                                                   the generator's per-world files OCTDIR/<tag>.txt)
#   python3 plant_numbers.py arc ARC_TABLE                          (arc.py's two tables, last doubling first)
#   python3 plant_numbers.py dose RES.jsonl ...                     (dose_an.py's per-world lines, any number of files)
#   python3 plant_numbers.py sweep RES.jsonl                        (the sweep's an.py output)
# Definitions are the note's: a sequence TAKES theta0 when its strongest frequency in the last doubling lies within the stated
# distance of theta0 (1.5e-5 for Table 4, 3e-4 for Table 5) with strength > 3 x the largest of the five shuffled controls;
# POSITIVE DENSITY in Table 4 = the density by doubling falls by less than a tenth over the last doubling (ratio > 0.9); in Table 5
# and the sweep the class FLAT of dose_an.py / an.py (ratio > 0.9 and not within 10 per cent of the curve).
import sys, re, json, os
import numpy as np

def rng(v, f='%.3f'):
    return (f + ' .. ' + f) % (min(v), max(v)) if v else 'none'

def table4(jobs, analysis, own, octdir):
    J = {l.split()[0]: l.split() for l in open(jobs) if l.strip()}
    A = {}
    for l in open(analysis):
        if not l.strip(): continue
        tag = l.split()[0]
        th = float(re.search(r'th=([-0-9.]+)', l).group(1))
        st = float(re.search(r'str=([0-9.]+)', l).group(1))
        cm, cx = map(float, re.search(r'ctl=([0-9.]+)/([0-9.]+)', l).group(1, 2))
        o = {int(q.split()[1]): int(q.split()[2]) for q in open(os.path.join(octdir, tag + '.txt')) if q.startswith('oct ')}
        ratio = (o[21] / 2 ** 21) / (o[20] / 2 ** 20)
        t0 = float(J[tag][1]); a = float(J[tag][2]); s = int(J[tag][3])
        arm = 'untilted' if a == 0 else ('OPP' if s == -1 else 'AT')
        A[tag] = dict(arm=arm, t0=t0, th=th, st=st, cm=cm, cx=cx, ratio=ratio,
                      takes=abs(th - t0) <= 1.5e-5 and st > 3 * cx, pos=ratio > 0.9)
    O = {}
    for l in open(own):
        p = [x.strip() for x in l.strip().strip('|').split('|')]
        if len(p) < 8: continue
        O[p[0]] = dict(th=float(p[1]), mid=float(p[3]), c=float(p[4]), win=float(p[5]), cwin=float(p[7]))
    print('TABLE 4 (takes theta0: within 1.5e-5 and strength > 3 x control max; positive density: ratio of the last two doublings > 0.9)')
    for arm, name in (('OPP', 'tilted opposite zero'), ('AT', 'tilted towards zero'), ('untilted', 'untilted (a = 0)')):
        w = [r for r in A.values() if r['arm'] == arm]
        if w: print('  %-22s takes %d of %d   positive density %d of %d' % (name, sum(r['takes'] for r in w), len(w), sum(r['pos'] for r in w), len(w)))
    w = [r for r in A.values() if r['arm'] == 'OPP']
    if w:
        print('  OPP: |strongest - theta0| (printed to 5 digits) max %.1e; strength %s; controls (mean and max) %s'
              % (max(abs(r['th'] - r['t0']) for r in w), rng([r['st'] for r in w]), rng([r['cm'] for r in w] + [r['cx'] for r in w])))
    w = [r for r in A.values() if r['arm'] == 'AT']
    if w:
        d = sorted(r['ratio'] for r in w if not r['pos'])
        print('  AT: decreasing %d, ratios of the last two doublings %s' % (len(d), ' '.join('%.2f' % x for x in d)))
        print('  AT: positive density %d, at strongest frequencies %s' % (sum(r['pos'] for r in w), rng([r['th'] for r in w if r['pos']], '%.4f')))
    w = [r for r in A.values() if r['arm'] == 'untilted']
    if w: print('  untilted: decreasing %d, positive density %d' % (sum(not r['pos'] for r in w), sum(r['pos'] for r in w)))
    print('AT EACH SEQUENCE\'S OWN STRONGEST FREQUENCY (own_cols): the share within 1/3 of the centre (the arc of length one third about it)')
    arms = {t: A[t]['arm'] for t in O if t in A}
    for arm in ('OPP', 'AT', 'untilted'):
        v = [O[t]['win'] for t in O if arms.get(t) == arm]
        if v: print('  %-8s %s' % (arm, rng(v)))
    if O: print('  shuffled controls, all rows: %s' % rng([O[t]['cwin'] for t in O]))
    v = sorted((O[t]['mid'], t) for t in O if arms.get(t) == 'OPP')
    if v:
        rest = v[1:] if len(v) > 1 else v
        print('  OPP: middle-third share, all but the lowest (%d): %s; their centres %s' % (len(rest), rng([m for m, _ in rest]), rng([O[t]['c'] for _, t in rest])))
        print('  OPP: the lowest middle-third share %.3f (%s), centre %.3f' % (v[0][0], v[0][1], O[v[0][1]]['c']))

def arc(table):
    blocks, cur = [], None
    for l in open(table):
        if l.startswith('## '): cur = []; blocks.append(cur)
        elif l.startswith('| 0.') and cur is not None: cur.append([x.strip() for x in l.strip().strip('|').split('|')])
    for name, rows in zip(('last doubling', 'doubling before'), blocks):
        nc, w = [float(p[6]) for p in rows], [float(p[11]) for p in rows]
        print('ARC (%s, the arc between the 0.5 and 99.5 per cent quantiles of the phases about their centre c): ||c|| %s; width %s'
              % (name, rng(nc), rng(w)))
        # the arc lemma's condition ||centre|| >= 3w/2 (w = the 99 per cent width), read about two centres: the arc's own
        # midpoint c + (lo + hi)/2 (the note's reading), and the centre c of the phases
        for cname, cen in (('the arc\'s own midpoint', lambda c, lo, hi: c + (lo + hi) / 2), ('the centre c of the phases', lambda c, lo, hi: c)):
            ok, ex = 0, []
            for p in rows:
                c, lo, hi, w99 = float(p[5]), float(p[7]), float(p[8]), float(p[11])
                m = cen(c, lo, hi) % 1.0; nm = min(m, 1 - m)
                if nm >= 1.5 * w99: ok += 1
                else: ex.append(w99 - nm / 1.5)
            print('  the condition ||centre|| >= 3w/2 about %s holds in %d of %d; the others exceed it in width by %s (largest %s)'
                  % (cname, ok, len(rows), ' '.join('%.4f' % x for x in sorted(ex)) or '-', '%.4f' % max(ex) if ex else '-'))
        if name == 'last doubling' and rows:
            p = min(rows, key=lambda p: float(p[11])); c = float(p[5])
            print('  narrowest arc: theta0 %s a %s seed %s: width %.3f, from %.3f to %.3f about the centre %.3f'
                  % (p[0], p[1], p[2], float(p[11]), c + float(p[7]), c + float(p[8]), c))
            print('  refined strongest frequency: max |theta* - theta0| = %.2e' % max(abs(float(p[3]) - float(p[0])) for p in rows))

def dose(files):
    R = {}
    for f in files:
        for l in open(f): r = json.loads(l); R[r['tag']] = r
    R = list(R.values())
    def takes(r): return r['strength'] > 3 * r['ctlmax'] and abs(r['diff']) <= 3e-4
    print('TABLE 5 (first figure: takes theta0 within 3e-4 with strength > 3 x control max; in brackets: FLAT)')
    for L in sorted(set(r['L'] for r in R)):
        cells = []
        for a in sorted(set(r['a'] for r in R if r['L'] == L)):
            w = [r for r in R if r['L'] == L and r['a'] == a]
            cells.append('a=%.2f: %d (%d of %d)' % (a, sum(takes(r) for r in w), sum(r['cls'] == 'FLAT' for r in w), len(w)))
        t = [abs(r['diff']) for r in R if r['L'] == L and takes(r)]
        print('  L=%d  %s' % (L, '  '.join(cells)))
        print('  L=%d  median |strongest - theta0| of the %d that take theta0: %s' % (L, len(t), '%.2e' % np.median(t) if t else '-'))
        c = [r for r in R if r['L'] == L and r['cls'] == 'CURVE' and takes(r)]
        if c: print('  L=%d  on the curve but taking theta0: %s' % (L, ', '.join('%s strength %.3f' % (r['tag'], r['strength']) for r in sorted(c, key=lambda r: r['tag']))))
    v = []
    for L in sorted(set(r['L'] for r in R)):
        for a in sorted(set(r['a'] for r in R if r['L'] == L and r['a'] > 0)):
            v.append(np.mean([r['bre'] for r in R if r['L'] == L and r['a'] == a]) / a)
    if v: print('  mean Re B^(theta0)/|B| of a cell divided by a: %s' % rng(v))

def sweep(res):
    R = [json.loads(l) for l in open(res)]
    o = [r for r in R if r['s'] == -1]; t = [r for r in R if r['s'] == 1]
    if o:
        print('SWEEP, tilted opposite zero (%d): FLAT %d; max |strongest - theta0| %.2e; within 1e-5: %d (locked field: %d); strength %s; controls max %.4f'
              % (len(o), sum(r['cls'] == 'FLAT' for r in o), max(abs(r['diff']) for r in o), sum(abs(r['diff']) <= 1e-5 for r in o),
                 sum(r['locked'] for r in o), rng([r['strength'] for r in o]), max(r['ctlmax'] for r in o)))
        q = [r['th'] for r in o if abs(r['theta0'] - 0.3333) < 1e-9]
        if q: print('  theta0 = 0.3333: strongest frequencies %s (1/3 = %.10f)' % (' '.join('%.10f' % x for x in q), 1 / 3))
    if t:
        print('SWEEP, tilted towards zero (%d): within 3e-4 of theta0: %d (nearest %.2e); CURVE %d, OTHER %d, FLAT %d'
              % (len(t), sum(abs(r['diff']) <= 3e-4 for r in t), min(abs(r['diff']) for r in t),
                 sum(r['cls'] == 'CURVE' for r in t), sum(r['cls'] == 'OTHER' for r in t), sum(r['cls'] == 'FLAT' for r in t)))
    print('SWEEP: eventually periodic with period <= 65536: %d of %d' % (sum(bool(r['period']) for r in R), len(R)))

if __name__ == '__main__':
    k = sys.argv[1]
    if k == 'table4': table4(*sys.argv[2:6])
    elif k == 'arc': arc(sys.argv[2])
    elif k == 'dose': dose(sys.argv[2:])
    elif k == 'sweep': sweep(sys.argv[2])
    else: sys.exit('usage: see the head of this file')
