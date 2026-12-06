# grow_numbers.py -- NEW in the package: the numbers of Section 3 on the 1971 recursion and its closure that the note reads off the
# outputs of grow_model_pn (the recursion started from p(1) = p(2) = 1, its 'PT' lines: n = 2^j, p(n), the count A(n) = sum of p up
# to n, s(n)) and of grow_closure_refine.py (its EXT tables), plus the closure with pi/2 at n = 10^7 from its closed form.
# usage: python3 grow_numbers.py OUT26 EXT      (OUT26 = grow_model_pn 1 k:2 1 26 output; EXT = grow_closure_refine.py const output)
import sys, math
pt = {}
for l in open(sys.argv[1]):
    w = l.split()
    if w and w[0] == 'PT': pt[int(w[1])] = (float(w[3]), float(w[4]), float(w[5]))
ext = {}; sec = None
for l in open(sys.argv[2]):
    w = l.split()
    if not w: continue
    if w[0].startswith('EXT'): sec = w[0]; ext.setdefault(sec, {}); continue
    if sec and w[0].isdigit(): ext[sec][int(w[0])] = w[1:]
print('(1) the recursion from p(1) = p(2) = 1: its count A(N) over sqrt(N ln N)')
for j in (20, 24, 25):
    N = 2.0 ** j; print('    N = 2^%d: A = %.4f, A / sqrt(N ln N) = %.4f' % (j, pt[j][1], pt[j][1] / math.sqrt(N * math.log(N))))
print('(2) the closure with its effective constant against the recursion (per cent; grow_closure_refine.py EXT1, EXT2)')
e2 = {j: float(v[-2]) for j, v in ext['EXT2'].items() if v[0] != '--'}       # clos_ceff, octave means, recursion exists
e1 = {j: float(v[-1]) for j, v in ext['EXT1'].items()}                        # clos_ceff, point values at n = 2^j
o = [j for j in e2 if 17 <= j <= 24]; p = [j for j in e1 if 17 <= j <= 25]
print('    octave means on (2^j, 2^(j+1)], j = %d .. %d: %s; largest |.| %.3f' % (min(o), max(o), ' '.join('%+.3f' % e2[j] for j in o), max(abs(e2[j]) for j in o)))
print('    point values at n = 2^j, j = %d .. %d: %s; largest |.| %.3f' % (min(p), max(p), ' '.join('%+.3f' % e1[j] for j in p), max(abs(e1[j]) for j in p)))
print('(3) the expansion A_N against the recursion (EXT3, EXT4), per cent')
for j in (20, 24, 25):
    v = ext['EXT3'][j]; print('    N = 2^%d: A_N %s, the main term alone %s' % (j, v[5], v[-2]))
lim = 2 / math.sqrt(math.pi)
import re
r30 = float(re.search(r"'30: ([0-9.]+)'", [l for l in open(sys.argv[2]) if l.startswith('EXT4')][0]).group(1))
print('    A_N / sqrt(N ln N) at 2^30: %.4f; the limit 2/sqrt(pi) = %.4f; above it by %.2f per cent' % (r30, lim, 100 * (r30 / lim - 1)))
print('(4) the closure with pi/2 at n = 10^7, and the effective constant\'s raise nearby (EXT1)')
n = 1e7; c = math.pi / 2; lam = 10.0
for _ in range(100): lam = 0.5 * math.log(c * lam * n)
print('    lambda = %.4f, d = lambda e^-lambda = %.4e (= sqrt(lambda/(pi/2 n)) = %.4e); 10^7 = 2^%.2f' % (lam, lam * math.exp(-lam), math.sqrt(lam / (c * n)), math.log2(n)))
for j in (23, 24):
    v = ext['EXT1'][j]; a, b = float(v[-2]), float(v[-1])
    print('    at 2^%d: closure(c_eff) / closure(pi/2) = %.4f' % (j, (1 + b / 100) / (1 + a / 100)))
