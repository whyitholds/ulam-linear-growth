# grow_a2_numbers.py -- NEW in the package: the numbers of Section 3 that the note reads off the stored runs of the second program
# (grow2: the rule 'exactly s' from an initial set, with the line read by grow_fourier.py on (2^23, 2^24]) and of the recursion run
# from the same initial set (model, to 2^24). It reads only those output files (out/a2/<name>.txt, out/a2/model_<name>.txt).
# The groups are named as the note names them; the numbers are computed here.
# usage (cwd holding out/a2/): python3 grow_a2_numbers.py
import math, re
def oct_(f): return {int(l.split()[1]): float(l.split()[2]) for l in open(f) if l.startswith('oct ')}
def head(f): return open(f).readline().split()
def four(f):
    l = [x for x in open(f) if x.startswith('fourier')][0]
    m = re.search(r'count (\d+) .* top line ([0-9.na]+) at theta ([0-9.]+) .* ARM line ([0-9.]+)', l)
    return int(m[1]), float(m[2]), float(m[3]), float(m[4])
def rep_top(f):
    r = [l.split() for l in open(f) if l.startswith('rep ')]
    return int(r[-1][1]), float(r[-1][r[-1].index('allLL') + 1])
A = 'out/a2/%s.txt'; M = 'out/a2/model_%s.txt'
DEC = ['s0_p06b2', 's1_p06b2', 's1_p09b1', 's1_p09b2', 's2_p09b1', 's2_p09b2']
print('(a) the six decreasing sequences against the recursion from the same initial set: sequence / recursion, terms on (2^j, 2^(j+1)]')
late, early, early14 = [], [], []
for n in DEC:
    w, m = oct_(A % n), oct_(M % n); L = int(head(A % n)[head(A % n).index('L') + 1])
    js = [j for j in sorted(m) if 2 ** j >= L and j in w and m[j] > 0]
    r = {j: w[j] / m[j] for j in js}
    j0 = min(j for j in js if all(abs(r[k] - 1) <= 0.02 for k in js if k >= j))
    late += [r[j] for j in js if j >= j0]; early += [r[j] for j in js if j <= 17]; early14 += [r[j] for j in js if 14 <= j <= 17]
    print('  %-9s %s   within 2 per cent from 2^%d on' % (n, ' '.join('%d:%.3f' % (j, r[j]) for j in js), j0))
print('  from there on, all six: %.3f .. %.3f' % (min(late), max(late)))
print('  below 2^18 (j <= 17, from the first doubling above L): %.3f .. %.3f; on j = 14 .. 17 only: %.3f .. %.3f' % (min(early), max(early), min(early14), max(early14)))
def line(names, label, wl=False):
    v = [(n,) + four(A % n) for n in names]
    print('  %s: %s' % (label, '; '.join('%s %.4f at %.7f%s' % (n, s, t, (' (1/theta = %.3f L)' % (1 / t / 2000)) if wl else '') for n, c, s, t, a in v)))
    s = [x[2] for x in v]; print('    strength %.4f .. %.4f; the uniform arm %.4f .. %.4f; terms in the window %d .. %d'
                                % (min(s), max(s), min(x[4] for x in v), max(x[4] for x in v), min(x[1] for x in v), max(x[1] for x in v)))
    if wl: print('    1/theta in units of L: %.3f .. %.3f' % (min(1 / x[3] / 2000 for x in v), max(1 / x[3] / 2000 for x in v)))
print('(b) the strongest frequency of (2^23, 2^24] (grow_fourier.py) and the arm of the same count drawn uniformly')
line(['s1_p06b1', 's1_p03b2', 's2_p06b1', 's2_p06b2', 's3_p06b1', 's3_p06b2', 's3_p09b1', 's4_p06b1', 's4_p06b2', 's4_p09b1', 's4_p09b2'], 'positive density, thick initial sets, rules exactly 1 .. 4', True)
line(['s0_p06b1'], 'positive density, thick initial set, the rule none', True)
line(['s2_k4', 's3_k6', 's4_k12', 's4_k16'], 'small initial sets under the rules exactly s, s = 2, 3, 4: {1..4} (s = 2), {1..6} (s = 3), {1..12} and {1..16} (s = 4)')
line(['s1_a2000', 's0_p09b1', 's0_p09b2'], 'eventually periodic, thick initial sets ([1, 2000] under exactly 1; two under none)')
line(DEC, 'the six decreasing sequences')
print('(c) the share of the terms of the top doubling whose every representation has both summands above L (rep line, allLL)')
for g, names in (('five decreasing, rules exactly 1 and 2', DEC[1:]), ('two with positive density', ['s1_p03b2', 's1_p06b1'])):
    v = [(n,) + rep_top(A % n) for n in names]
    print('  %s: %s; range %.3f .. %.3f' % (g, ', '.join('%s %.3f on (2^%d, 2^%d]' % (n, s, j, j + 1) for n, j, s in v), min(x[2] for x in v), max(x[2] for x in v)))
