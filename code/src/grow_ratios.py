# grow_ratios.py -- NEW in the package: the factor by which the density by doubling falls from one doubling to the next,
# d_(j+1) / d_j (unrounded densities, d_j = #(2^j, 2^(j+1)] / 2^j), for the reference curve and for each of the sequences that
# follow it at the largest height computed. Definitions are grow_fates.py's: U_j = the median over the L = 2000 decreasing
# sequences (U_29 from the run to 2^30), 'on' at j = within 5 per cent of U_j, a sequence follows the curve when it is on at its top;
# it joins the curve at the first doubling of its last unbroken stretch on it.
# usage (cwd holding out/w_*.txt and out/t_p06.txt, as grow_fates.py): python3 grow_ratios.py
import glob, statistics as st
from grow_read import read, dens
D = {f: dens(read(f)[1], 11) for f in glob.glob('out/w_*.txt') + ['out/t_p06.txt']}
ref = [f for f in D if ('L2000' in f or 't_p06' in f) and 28 in D[f] and D[f][28] < 1.5e-4]
U = {j: st.median(D[f][j] for f in ref) for j in range(19, 29)}
U[29] = D['out/t_p06.txt'][29]
c = {j: U[j + 1] / U[j] for j in range(19, 29)}
print('the curve U_j: factor U_(j+1)/U_j for j = 19 .. 28: ' + ' '.join('%d:%.4f' % (j, c[j]) for j in sorted(c)))
k = [c[j] for j in range(22, 29)]
print('the curve on the doublings it is printed for, (2^22, 2^23] to (2^29, 2^30]: factors %.4f .. %.4f' % (min(k), max(k)))
allst, last, later = [], [], []
n = 0
for f, d in sorted(D.items()):
    top = max(d); on = [j for j in U if j in d and abs(d[j] / U[j] - 1) < 0.05]
    if not (on and top in on): continue
    j0 = top
    while j0 - 1 in on: j0 -= 1
    s = [d[j + 1] / d[j] for j in range(j0, top)]
    n += 1; allst += s; last.append(s[-1]); later += s[1:]
    print('%-26s joins 2^%d top 2^%d  factors from joining: %s   min %.4f max %.4f  last %.4f'
          % (f.split('/')[-1][:-4], j0, top, ' '.join('%.4f' % x for x in s), min(s), max(s), s[-1]))
print('sequences following the curve at their top: %d' % n)
print('their factor on the last doubling computed: %.4f .. %.4f' % (min(last), max(last)))
print('their factors on every doubling from joining the curve: %.4f .. %.4f' % (min(allst), max(allst)))
print('the same without the first doubling after joining: %.4f .. %.4f' % (min(later), max(later)))
