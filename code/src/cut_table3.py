# A3 table: per world — basis size, longest run, top complete doubling, density there, alpha over the last two
# doublings, the fate (THIN: alpha_last < 0.8; PLATEAU: |alpha - 1| < 0.05 on both; else MIXED), run-killed share of
# non-members (THE LEMMA) at 2^13 and at the top, the share of gaps <= L and the median silence (gap > L) at the top.
import glob, math, os, re, sys
from collections import defaultdict
def parse(f):
    W = {'oct': {}, 'kill': {}, 'gaps': {}}
    for l in open(f):
        w = l.split()
        if w[0] == 'world': W['h'] = dict(zip(w[1::2], w[2::2]))
        elif w[0] == 'oct': W['oct'][int(w[1])] = int(w[2])
        elif w[0] == 'kill': W['kill'][int(w[1])] = [int(x) for x in w[2:]]
        elif w[0] == 'gaps': W['gaps'][int(w[1])] = w[2:]
    return W
rows = {}
for f in sorted(glob.glob('out/a3/*.txt')):
    n = os.path.basename(f)[:-4]
    if n.startswith('gate'): continue
    W = parse(f); h = W['h']; o = W['oct']; J = max(o)
    d = {j: o[j] / 2 ** j for j in o}
    a = lambda j: 1 + math.log2(d[j] / d[j - 1]) if d[j - 1] > 0 and d[j] > 0 else float('nan')
    al = (a(J - 1), a(J))
    fate = 'THIN' if al[1] < 0.8 else ('PLATEAU' if abs(al[0] - 1) < 0.05 and abs(al[1] - 1) < 0.05 else 'MIXED')
    K = W['kill']; kj = sorted(K)
    ks = lambda j: K[j][3] / K[j][1] if j in K and K[j][1] else float('nan')
    g = W['gaps'].get(J - 1) or W['gaps'].get(J)
    rows[n] = dict(nb=int(h['nbasis']), lr=int(h['longest_run']), J=J + 1, d=d[J], dd=[d[j] for j in range(J - 4, J + 1)], al=al, fate=fate,
                   k13=ks(13), ktop=ks(kj[-1]) if kj else float('nan'), g=g, n=n)
for n in sorted(rows, key=lambda n: (n.split('_')[0], int(n.split('_k')[1]), n)):
    r = rows[n]
    print('%-14s basis %4d run<=%-4d top 2^%-2d d %.3e  alpha %.3f %.3f  %-7s  runkilled 2^13 %.3f top %.4f  gaps<=L %s  med.silence %s' % (
        n, r['nb'], r['lr'], r['J'], r['d'], r['al'][0], r['al'][1], r['fate'], r['k13'], r['ktop'], r['g'][1] if r['g'] else '-', r['g'][3] if r['g'] else '-'))
