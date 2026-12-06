# depart: the FINAL UPWARD DEPARTURE of each world from its (L,p) track.
# track_j = median d_j over the worlds of the same (L,p) in out/ that stay within 3% of U (fate3's curve) at j=26..29
# (the decaying siblings; L=8000 worlds approach U from below, so the track, not U, is the reference before 2^26).
# departure octave J = the first j >= 19 such that d_j/track_j > 1+tol for every j' >= j and the top ratio > 1.10.
# on-U-before: whether the world was within tol of U at some octave before J.  usage: depart.py [tol]
import glob, re, sys, statistics as st
sys.path.insert(0, 'code'); from read import read, dens; from fate3 import U
tol = float(sys.argv[1]) if len(sys.argv) > 1 else 0.03
W = {}
for f in sorted(glob.glob('out/w_*.txt')):
    if 'cut' in f: continue
    m = re.match(r'out/w_L(\d+)_p([\d.]+)_b(\d+)', f); W[f] = ((int(m[1]), m[2], int(m[3])), dens(read(f)[1], 19))
keys = sorted({k[:2] for k, _ in W.values()})
res = {}
for key in keys:
    mem = [(k, d) for k, d in W.values() if k[:2] == key]
    sib = [d for k, d in mem if all(j in d and abs(d[j] / U[j] - 1) <= 0.03 for j in (26, 27, 28, 29))]
    tr = {j: st.median(d[j] for d in sib) for j in range(19, 30)}
    for k, d in sorted(mem):
        js = [j for j in sorted(d) if j in tr]; r = {j: d[j] / tr[j] for j in js}
        J = None
        for j in js:
            if all(r[i] > 1 + tol for i in js if i >= j) and r[js[-1]] > 1.10: J = j; break
        onU = [j for j in js if (J is None or j < J) and abs(d[j] / U[j] - 1) <= tol]
        res[k] = (J, onU, js[-1])
        print('L%-5d p%-4s b%d  depart@%-4s top%d  onU-before:%-14s ratios-to-track:' % (k[0], k[1], k[2], J, js[-1], (('%d..%d' % (min(onU), max(onU))) if onU else 'never')),
              ' '.join('%d:%.3f' % (j, r[j]) for j in js))
    print('  track(%s): %d siblings' % (str(key), len(sib)))
print('\nHAZARD per doubling (tol %.2f): at (L,p): j -> departures / at-risk-entering-j (on track at j-1)' % tol)
for key in keys:
    ks = [k for k in res if k[:2] == key]; line = []
    for j in range(20, 30):
        risk = [k for k in ks if res[k][2] >= j and (res[k][0] is None or res[k][0] >= j)]
        dep = [k for k in risk if res[k][0] == j]
        line.append('%d:%d/%d' % (j, len(dep), len(risk)))
    print('L%d p%s (%d worlds):' % (key[0], key[1], len(ks)), ' '.join(line))
