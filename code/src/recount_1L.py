# recount_1L.py -- the counts and distances of Sections 3 and 4 of the growth note under its one definition: a sequence 'takes' theta0
# when the strongest frequency of its last doubling lies within 1/L of theta0 and its strength exceeds 3 x the largest of the five shuffled
# controls. Reads only the stored outputs in data/ of this package. usage: python3 -B recount_1L.py     ($DR = the data folder, default data)
import sys, json, re, os, math

D = os.environ.get('DR', 'data')
def rel(p): return 'data/' + os.path.relpath(p, D)

def jsonl(path):
    out = []
    for i, l in enumerate(open(path), 1):
        if l.strip(): r = json.loads(l); r['_src'] = '%s:%d' % (rel(path), i); out.append(r)
    return out

def u(dist, L): return dist * L          # distance in units of 1/L

print('=' * 100)
print('Section 4.1 and 4.3: tilt opposite zero')
print('=' * 100)

# --- 1a. Table 4, opposite-zero arm: analysis.txt (th printed to 5 decimals, strength, control) and arc_table.txt (refined th*)
an = os.path.join(D, 'plant/noteplant/analysis.txt'); arc = os.path.join(D, 'plant/noteplant/arc_table.txt')
jobs = {l.split()[0]: l.split() for l in open(os.path.join(D, 'plant/noteplant/jobs.txt')) if l.strip()}
A = {}
for i, l in enumerate(open(an), 1):
    if not l.strip(): continue
    tag = l.split()[0]
    th = float(re.search(r'th=([-0-9.]+)', l).group(1)); st = float(re.search(r'str=([0-9.]+)', l).group(1))
    cm, cx = map(float, re.search(r'ctl=([0-9.]+)/([0-9.]+)', l).group(1, 2))
    d = [float(x) for x in re.search(r'd\(13\.\.21\)=([ 0-9.]+)\|', l).group(1).split()]
    t0, a, s = float(jobs[tag][1]), float(jobs[tag][2]), int(jobs[tag][3])
    A[tag] = dict(th=th, st=st, cx=cx, ratio=d[-1] / d[-2], t0=t0, a=a, s=s, src='%s:%d' % (rel(an), i))
REF = {}
for i, l in enumerate(open(arc), 1):
    if l.startswith('## Octave before'): break
    if l.startswith('| 0.'):
        p = [x.strip() for x in l.strip().strip('|').split('|')]
        tag = 't%s_a%s_s-1_b%s' % (p[0], p[1], p[2]); REF[tag] = (float(p[3]), '%s:%d' % (rel(arc), i))
L = 2000
print('\n1a. Table 4, tilted opposite zero (L = %d, 1/L = %.1e); th* = arc_table refined value, strength/control from analysis.txt' % (L, 1 / L))
mx = 0
for tag in sorted(t for t in A if A[t]['s'] == -1 and A[t]['a'] > 0):
    r = A[tag]; ths, src = REF[tag]; dd = ths - r['t0']; mx = max(mx, abs(dd))
    print('  %-22s level %s ratio %.3f  th*=%.9f  th*-th0=%+.3e (%.4f/L; 5-digit reading %+.0e)  strength %.3f  ctl max %.3f  [%s; %s]'
          % (tag, 'yes' if r['ratio'] > 0.9 else 'NO ', r['ratio'], ths, dd, u(dd, L), r['th'] - r['t0'], r['st'], r['cx'], src, r['src']))
print('  largest |th*-th0| = %.3e = %.4f/L' % (mx, u(mx, L)))
for arm, cond in (('OPP', lambda r: r['s'] == -1 and r['a'] > 0), ('AT', lambda r: r['s'] == 1 and r['a'] > 0), ('untilted', lambda r: r['a'] == 0)):
    w = [r for r in A.values() if cond(r)]
    old = sum(abs(r['th'] - r['t0']) <= 1.5e-5 and r['st'] > 3 * r['cx'] for r in w)
    new = sum(abs(r['th'] - r['t0']) < 1 / L and r['st'] > 3 * r['cx'] for r in w)
    near = min(abs(r['th'] - r['t0']) for r in w)
    print('  Table 4 %-8s takes theta0: old rule (1.5e-5) %d of %d; under 1/L %d of %d; nearest |th-th0| %.2e = %.3f/L; levelled (ratio>0.9) %d'
          % (arm, old, len(w), new, len(w), near, u(near, L), sum(r['ratio'] > 0.9 for r in w)))

# --- 1b. Table 5 (dose): res_L*.jsonl and res_a0_L*.jsonl
print('\n1b. Table 5 (dose), every sequence; takes = strength > 3 x ctlmax and |diff| within the window')
R = []
for Lx in (500, 2000, 8000):
    for f in ('plant/dose/res_L%d.jsonl' % Lx, 'plant/dose/res_a0_L%d.jsonl' % Lx):
        R += jsonl(os.path.join(D, f))
seen = {}
for r in R: seen[r['tag']] = r
R = sorted(seen.values(), key=lambda r: (r['L'], r['a'], r['theta0'], r['seed']))
def tk(r, w): return r['strength'] > 3 * r['ctlmax'] and abs(r['diff']) < w
changed = []
for Lx in (500, 2000, 8000):
    print('  L = %d, 1/L = %.2e' % (Lx, 1 / Lx))
    for a in sorted(set(r['a'] for r in R if r['L'] == Lx)):
        w = [r for r in R if r['L'] == Lx and r['a'] == a]
        o = sum(r['strength'] > 3 * r['ctlmax'] and abs(r['diff']) <= 3e-4 for r in w); n = sum(tk(r, 1 / Lx) for r in w)
        flat = sum(r['cls'] == 'FLAT' for r in w)
        print('    a=%.2f: takes old(3e-4) %d, under 1/L %d   (FLAT %d of %d)%s' % (a, o, n, flat, len(w), '   <-- CHANGES' if o != n else ''))
        for r in w:
            if (r['strength'] > 3 * r['ctlmax'] and abs(r['diff']) <= 3e-4) != tk(r, 1 / Lx): changed.append(r)
    t = [r for r in R if r['L'] == Lx and tk(r, 1 / Lx)]
    ds = sorted(abs(r['diff']) for r in t)
    med = (ds[len(ds) // 2] if len(ds) % 2 else 0.5 * (ds[len(ds) // 2 - 1] + ds[len(ds) // 2])) if ds else float('nan')
    print('    takes under 1/L: %d; their median |diff| %.2e; largest %.2e = %.3f/L; FLAT among them %d; CURVE among them: %s'
          % (len(t), med, max(ds), u(max(ds), Lx), sum(r['cls'] == 'FLAT' for r in t),
             ', '.join('%s str %.3f [%s]' % (r['tag'], r['strength'], r['_src']) for r in t if r['cls'] == 'CURVE') or 'none'))
    if Lx == 500:
        near = sorted(u(d, Lx) for d in ds if u(d, Lx) <= 0.0175); far = sorted(u(d, Lx) for d in ds if u(d, Lx) > 0.0175)
        print('    L = 500 takes: %d within 0.0175/L; %d at %.4f/L to %.4f/L' % (len(near), len(far), far[0], far[-1]))
    lev = [r for r in R if r['L'] == Lx and r['cls'] == 'FLAT']
    print('    the levelled (FLAT) sequences at L=%d: %d; each |diff| in units of 1/L, strength, control max:' % (Lx, len(lev)))
    for r in lev:
        print('      %-26s a=%.2f |diff|=%.3e (%.3f/L) str %.3f ctlmax %.3f %s [%s]' % (r['tag'], r['a'], abs(r['diff']), u(abs(r['diff']), Lx),
              r['strength'], r['ctlmax'], 'TAKES(1/L)' if tk(r, 1 / Lx) else ('strong elsewhere' if r['strength'] > 3 * r['ctlmax'] else 'no line'), r['_src']))
    # sequences that are strong and within 3/L but not within 1/L (boundary check)
    b = [r for r in R if r['L'] == Lx and r['strength'] > 3 * r['ctlmax'] and 1 / Lx <= abs(r['diff']) < 3 / Lx]
    print('    strong, between 1/L and 3/L of theta0: %s' % (', '.join('%s %.3f/L' % (r['tag'], u(abs(r['diff']), Lx)) for r in b) or 'none'))
print('  sequences whose takes-verdict changes between 3e-4 and 1/L: %s' % (', '.join('%s (|diff| %.2e = %.3f/L, str %.3f, ctlmax %.3f, %s) [%s]'
      % (r['tag'], abs(r['diff']), u(abs(r['diff']), r['L']), r['strength'], r['ctlmax'], r['cls'], r['_src']) for r in changed) or 'none'))

# --- 1c. Section 4.3 (a): sets_read.json (sequence and recursion read by one reader on (2^21, 2^22])
sr = os.path.join(D, 'recfromsets/sets_read.json'); S = json.load(open(sr))
print('\n1c. Section 4.3 (a), %s; L = 2000' % rel(sr))
for who in ('seq', 'rec'):
    for arm, cond in (('OPP', lambda r: r['s'] == -1 and r['a'] > 0), ('AT', lambda r: r['s'] == 1 and r['a'] > 0), ('untilted', lambda r: r['a'] == 0)):
        w = [(i, r) for i, r in enumerate(S) if cond(r)]
        old = sum(abs(r[who + '_th'] - r['t0']) <= 3.5e-5 and r[who + '_str'] > 3 * r[who + '_ctl'] for i, r in w)
        new = sum(abs(r[who + '_th'] - r['t0']) < 1 / 2000 and r[who + '_str'] > 3 * r[who + '_ctl'] for i, r in w)
        mxd = max(abs(r[who + '_th'] - r['t0']) for i, r in w); mnd = min(abs(r[who + '_th'] - r['t0']) for i, r in w)
        print('  %s %-8s takes: old(3.5e-5) %d of %d; under 1/L %d of %d; |th-th0| from %.2e (%.3f/L) to %.2e (%.3f/L)'
              % (who, arm, old, len(w), new, len(w), mnd, u(mnd, 2000), mxd, u(mxd, 2000)))
print('  opposite-zero entries (sequence | recursion):')
for i, r in enumerate(S):
    if r['s'] != -1: continue
    print('    [%d] %-20s seq %s d21 %.3e |th-th0| %.2e (%.4f/L) str %.3f ctl %.3f | rec %s d21 %.3e |th-th0| %.2e (%.4f/L) str %.3f ctl %.3f'
          % (i, r['tag'], r['seq_cls'], r['seq_d21'], abs(r['seq_th'] - r['t0']), u(abs(r['seq_th'] - r['t0']), 2000), r['seq_str'], r['seq_ctl'],
             r['rec_cls'], r['rec_d21'], abs(r['rec_th'] - r['t0']), u(abs(r['rec_th'] - r['t0']), 2000), r['rec_str'], r['rec_ctl']))

# --- 1e. Section 4.3 (c), weak tilts: weaktilt/read_L*.json (sequence and recursion, one reader, 'takes' = 3.5e-5 in the note)
print('\n1e. Section 4.3 (c), weak tilts')
for Lx in (500, 2000, 8000):
    fj = os.path.join(D, 'weaktilt/read_L%d.json' % Lx); W = json.load(open(fj))
    for a in sorted(set(r['a'] for r in W)):
        w = [r for r in W if r['a'] == a]
        def cnt(who, win): return sum(abs(r[who + '_th'] - r['t0']) <= win and r[who + '_str'] > 3 * r[who + '_ctl'] for r in w)
        o_s, n_s, o_r, n_r = cnt('seq', 3.5e-5), cnt('seq', 1 / Lx - 1e-15), cnt('rec', 3.5e-5), cnt('rec', 1 / Lx - 1e-15)
        near = [(abs(r[who + '_th'] - r['t0']) * Lx, who, r['tag']) for r in w for who in ('seq', 'rec') if 3.5e-5 < abs(r[who + '_th'] - r['t0']) < 3 / Lx]
        print('  L=%d a=%.2f (%d sets): seq takes %d -> %d under 1/L; rec takes %d -> %d%s; between 3.5e-5 and 3/L: %s [%s]'
              % (Lx, a, len(w), o_s, n_s, o_r, n_r, '   <-- CHANGES' if (o_s, o_r) != (n_s, n_r) else '',
                 ', '.join('%s %s %.3f/L' % x[1:] + '' if False else '%s %s %.3f/L' % (x[1], x[2], x[0]) for x in near) or 'none', rel(fj)))

# --- 1d. the forty-two opposite zero: Table 4's 12 + the sweep's 30
sw = jsonl(os.path.join(D, 'plant/sweep/res.jsonl'))
print('\n1d. The forty-two of Section 4.1, tilted opposite zero (L = 2000): Table 4 (12, above) + the sweep (30):')
mx2 = 0
for r in sw:
    if r['s'] != -1: continue
    mx2 = max(mx2, abs(r['diff']))
    print('    %-20s %s ratio %.3f |diff| %.3e (%.4f/L) str %.3f ctlmax %.4f [%s]' % (r['tag'], r['cls'], r['ratio'], abs(r['diff']), u(abs(r['diff']), 2000), r['strength'], r['ctlmax'], r['_src']))
o = [r for r in sw if r['s'] == -1]
print('  sweep OPP: FLAT %d of %d; takes under 1/L %d of %d; old 3.4e-5 %d; largest |diff| %.3e = %.4f/L'
      % (sum(r['cls'] == 'FLAT' for r in o), len(o), sum(tk(r, 1 / 2000) for r in o), len(o), sum(abs(r['diff']) <= 3.4e-5 and r['strength'] > 3 * r['ctlmax'] for r in o), mx2, u(mx2, 2000)))
print('  all 42 opposite zero: largest distance %.3e = %.4f/L' % (max(mx, mx2), u(max(mx, mx2), 2000)))

print()
print('=' * 100)
print('Section 4.1: tilt towards zero: the forty-two (Table 4 s = +1, 12; the sweep s = +1, 30); L = 2000')
print('=' * 100)
lev = 0
for tag in sorted(t for t in A if A[t]['s'] == 1 and A[t]['a'] > 0):
    r = A[tag]; dd = r['th'] - r['t0']
    if r['ratio'] > 0.9: lev += 1
    print('  T4 %-20s ratio %.3f %s th %.5f |th-th0| %.4f (%.1f/L) str %.3f ctlmax %.3f %s [%s]' % (tag, r['ratio'], 'LEVELLED' if r['ratio'] > 0.9 else 'decr.   ',
          r['th'], abs(dd), u(abs(dd), 2000), r['st'], r['cx'], 'AT th0 (1/L)' if abs(dd) < 1 / 2000 else '', r['src']))
for r in sw:
    if r['s'] != 1: continue
    if r['cls'] == 'FLAT': lev += 1
    print('  SW %-20s %-5s ratio %.3f th %.7f |diff| %.3e (%.3f/L) str %.3f ctlmax %.4f %s [%s]' % (r['tag'], r['cls'], r['ratio'], r['th'], abs(r['diff']), u(abs(r['diff']), 2000),
          r['strength'], r['ctlmax'], 'AT th0 (1/L)%s' % (' and strong' if r['strength'] > 3 * r['ctlmax'] else '') if abs(r['diff']) < 1 / 2000 else '', r['_src']))
print('  levelled of the 42: %d (Table 4: ratio > 0.9; sweep: class FLAT = ratio > 0.9 and off the curve)' % lev)
w = [r for r in sw if r['s'] == 1]
print('  sweep towards zero: within 3e-4: %d; within 1/L: %d (and strong: %d); nearest %.3e = %.3f/L'
      % (sum(abs(r['diff']) <= 3e-4 for r in w), sum(abs(r['diff']) < 1 / 2000 for r in w), sum(tk(r, 1 / 2000) for r in w),
         min(abs(r['diff']) for r in w), u(min(abs(r['diff']) for r in w), 2000)))

print()
print('=' * 100)
print('Section 3: sequence / recursion by doubling, the six decreasing sequences (growth_a2/<name>.txt over model_<name>.txt)')
print('=' * 100)
def octs(f):
    o = {}
    for i, l in enumerate(open(f), 1):
        if l.startswith('oct '): o[int(l.split()[1])] = (float(l.split()[2]), i)
    return o
for n in ['s0_p06b2', 's1_p06b2', 's1_p09b1', 's1_p09b2', 's2_p09b1', 's2_p09b2']:
    fa = os.path.join(D, 'growth_a2/%s.txt' % n); fm = os.path.join(D, 'growth_a2/model_%s.txt' % n)
    w, m = octs(fa), octs(fm); top = max(j for j in m if j in w and m[j][0] > 0)
    rr = {j: w[j][0] / m[j][0] for j in range(18, top + 1)}
    print('  %-9s %s  top j=%d (2^%d, 2^%d]; last step %+.3f -> %s; seq top j=%d  [%s l.%d-%d; %s l.%d-%d]' % (
        n, ' '.join('%d:%.3f' % (j, rr[j]) for j in sorted(rr)), top, top, top + 1, rr[top] - rr[top - 1],
        'RISING' if rr[top] - rr[top - 1] > 0.005 else 'flat (|step| <= 0.005)', max(w), rel(fa), w[18][1], w[top][1], rel(fm), m[18][1], m[top][1]))

print()
print('=' * 100)
print('Section 3, Table 3 by pair: follows / left (+1) / positive density (ref_grow_fates.txt)')
print('=' * 100)
ff = os.path.join(D, 'ref_grow_fates.txt'); mixed_pd = mixed_any = 0
for i, l in enumerate(open(ff), 1):
    m = re.match(r'\((\d+), ([0-9.]+)\) (.*)', l)
    if not m or float(m.group(2)) == 1.0: continue
    fates = re.findall(r'(curve|plateau|escaped@\d+)\(top(\d+),([0-9.e+-]+)\)', m.group(3))[:3]  # the three b1..b3 (an extra 4th at (2000, 0.6) excluded)
    print('  (%s, %s) %s [%s:%d]' % (m.group(1), m.group(2), ' '.join('%s/top%s' % (f[0], f[1]) for f in fates), rel(ff), i))
print('  (the per-set local exponents a_last3 are in ref_grow_table.txt: L8000 p0.4 b1 l.51, p0.5 b1 l.54, p0.9 b3 l.65)')
