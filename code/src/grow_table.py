# compact table: per world, d_j*1e4 for j = 12..29 and alpha over the last two complete doublings
import glob, re, math, sys
from grow_read import read, dens, alpha
rows = []
for f in glob.glob('out/w_*.txt'):
    m = re.match(r'out/w_L(\d+)_p([\d.]+)_b(\d)\.txt', f); L, p, b = int(m[1]), float(m[2]), int(m[3])
    h, o = read(f); d = dens(o, 11); a = alpha(d)
    J0 = {500: 10, 2000: 12, 8000: 14}[L]
    rows.append((L, p, b, d, a, J0, h.split('basis ')[1].split()[0]))
rows.sort()
for L, p, b, d, a, J0, nb in rows:
    js = [j for j in sorted(d) if j >= J0]
    top = js[-1]; al = [a[j] for j in js[-3:] if j in a]
    print('L%-5d p%-5g b%d B%-5s top%2d | ' % (L, p, b, nb, top) + ' '.join('%6.2f' % (1e4 * d[j]) for j in js) + ' | a_last3 ' + ' '.join('%.3f' % x for x in al))
