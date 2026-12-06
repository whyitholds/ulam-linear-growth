# cut_numbers.py -- NEW in the package: the numbers of Appendix A and supplement S1 (runs in the initial set) that the note and its supplement read off the outputs of
# the run-cut runs: table3.py's table (one row per run: longest run, top doubling, density there, local exponents, fate THIN / PLATEAU
# / MIXED, the share of non-terms excluded through one run), the runs' own 'kill' lines, and, for the second experiment, the escape
# run's three cut runs (fate3.py's lines and the line read by anat.py). It computes nothing about the sequences.
# usage: python3 cut_numbers.py TABLE3_OUT A3_DIR FATE3_OUT ANAT_D_FILE
import sys, re
from collections import defaultdict
R = []
for l in open(sys.argv[1]):
    w = l.split(); n = w[0]
    if n.startswith('all'): continue
    m = re.match(r'p(\d+)_b(\d+)_k(\d+)', n)
    R.append(dict(n=n, p=int(m[1]), b=int(m[2]), k=int(m[3]), run=int(w[3].split('<=')[1]), top=int(w[5][2:]), d=float(w[7]),
                  a=(float(w[9]), float(w[10])), fate=w[11], kill13=float(w[14]), killtop=float(w[16])))
print('TABLE 8 (positive density PLATEAU / levels off or leaves the curve MIXED / decreasing THIN; all ten: PLATEAU (+MIXED))')
pos = {}
for k in sorted({r['k'] for r in R}, key=lambda k: (k != 0, k)):
    c = {p: defaultdict(int) for p in (90, 60)}
    for r in R:
        if r['k'] == k: c[r['p']][r['fate']] += 1
    P = c[90]['PLATEAU'] + c[60]['PLATEAU']; M = c[90]['MIXED'] + c[60]['MIXED']; pos[k] = P
    print('  %-6s p=0.9 %d/%d/%d   p=0.6 %d/%d/%d   all ten %d%s' % ('uncut' if k == 0 else k, c[90]['PLATEAU'], c[90]['MIXED'], c[90]['THIN'],
          c[60]['PLATEAU'], c[60]['MIXED'], c[60]['THIN'], P, ' (+%d)' % M if M else ''))
print('  positive density by cut k = 3 .. 20: %s; uncut %d' % (', '.join(str(pos[k]) for k in sorted(pos) if k), pos[0]))
u = [r for r in R if r['k'] == 0]
print('  longest uncut runs: p = 0.9 %d .. %d, p = 0.6 %d .. %d' % (min(r['run'] for r in u if r['p'] == 90), max(r['run'] for r in u if r['p'] == 90),
      min(r['run'] for r in u if r['p'] == 60), max(r['run'] for r in u if r['p'] == 60)))
th = [r for r in R if r['fate'] == 'THIN']; t28 = sorted([r for r in th if r['top'] == 28], key=lambda r: r['d'])
print('  decreasing: %d; computed to 2^28: %d, density on (2^27, 2^28]: %s; the largest %s %.3e' % (len(th), len(t28),
      '%.3e .. %.3e (all but the largest)' % (t28[0]['d'], t28[-2]['d']), t28[-1]['n'], t28[-1]['d']))
lv = sorted((r['a'][1], r['n']) for r in th if r['a'][1] >= 0.6)
print('  decreasing with a local exponent >= 0.6 on the last doubling: %d (%s)' % (len(lv), ', '.join('%s %.3f' % (n, a) for a, n in lv)))
print('  decreasing heights computed: 2^%d .. 2^%d' % (min(r['top'] for r in th), max(r['top'] for r in th)))
print('RUNS ACT EARLY (non-terms excluded through one run)')
print('  the %d decreasing sequences, on their top doubling: at most %.4f (%.2f per cent)' % (len(th), max(r['killtop'] for r in th), 100 * max(r['killtop'] for r in th)))
KT = []
for r in th:
    w = [l.split() for l in open('%s/%s.txt' % (sys.argv[2], r['n'])) if l.startswith('kill ')][-1]
    KT.append((int(w[5]) / int(w[3]), r['n'], int(w[5]), int(w[3])))
print('  the same exactly: at most %d of the %d non-terms among the integers drawn (%.6f per cent), %s' % (max(KT)[2], max(KT)[3], 100 * max(KT)[0], max(KT)[1]))
lr = [r for r in R if r['run'] >= 50]; ks = []
for r in lr:
    K = {int(l.split()[1]): [int(x) for x in l.split()[2:]] for l in open('%s/%s.txt' % (sys.argv[2], r['n'])) if l.startswith('kill ')}
    v = [K[j][3] / K[j][1] for j in (12, 13) if j in K]; ks += v
    print('  %-10s longest run %d: share at 2^12, 2^13: %s' % (r['n'], r['run'], ' '.join('%.3f' % x for x in v)))
print('  initial sets with runs of 50 or more (%d): %.3f .. %.3f' % (len(lr), min(ks), max(ks)))
KJ = {12: [], 13: []}
for r in lr:
    for l in open('%s/%s.txt' % (sys.argv[2], r['n'])):
        w = l.split()
        if w[0] == 'kill' and int(w[1]) in KJ: KJ[int(w[1])].append(int(w[5]) / int(w[3]))
print('  the same shares to four digits: on (2^12, 2^13] %.4f .. %.4f, on (2^13, 2^14] %.4f .. %.4f' % (min(KJ[12]), max(KJ[12]), min(KJ[13]), max(KJ[13])))
print('THE SECOND EXPERIMENT (the escape run\'s three cut sets, cut at k = 3)')
F = [l for l in open(sys.argv[3]) if '_cut' in l]
for l in F: print('  ' + ' '.join(l.split()[:2]) + '  ' + ' '.join(l.split()[-3:]))
th_cut = re.findall(r'TOP ([\d.]+) @theta ([\d.]+)', open(sys.argv[4]).read())
print('  the one that does not follow the curve: its line %s' % '; '.join('strength %s at theta %s' % x for x in th_cut))
follow = sum(1 for l in F if l.split()[1].startswith('curve')); plat = len(F) - follow
print('  follow the curve: %d of %d; positive density: %d' % (follow, len(F), plat))
print('TOGETHER, cut at k = 3: positive density in %d + %d = %d of %d + %d = %d' % (pos[3], plat, pos[3] + plat,
      sum(1 for r in R if r['k'] == 3), len(F), sum(1 for r in R if r['k'] == 3) + len(F)))
