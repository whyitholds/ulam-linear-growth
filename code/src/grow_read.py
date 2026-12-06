# THE READER: members per integer by doubling, d_j = #(2^j, 2^(j+1)] / 2^j, and the local exponent
# alpha_j = 1 + log2(d_j / d_(j-1)) (a counting function ~ N^alpha has d_j / d_(j-1) = 2^(alpha-1)).
# Reads grow's output files (complete octaves only). usage: python3 read.py file [file ...] [--from J]
import sys, math, re
def read(path):
    oct = {}; head = None
    for line in open(path):
        w = line.split()
        if w[0] == 'world': head = line.strip()
        if w[0] == 'oct': oct[int(w[1])] = int(w[2])
    return head, oct
def dens(oct, J0=11):
    return {j: oct[j] / 2 ** j for j in sorted(oct) if j >= J0}
def alpha(d):
    js = sorted(d); return {j: (1 + math.log2(d[j] / d[js[i - 1]])) if d[js[i - 1]] > 0 and d[j] > 0 else float('nan')
                           for i, j in enumerate(js) if i > 0}
if __name__ == '__main__':
    args = [a for i, a in enumerate(sys.argv[1:]) if not a.startswith('--') and sys.argv[i] != '--from']
    J0 = int(sys.argv[sys.argv.index('--from') + 1]) if '--from' in sys.argv else 11
    for f in args:
        h, o = read(f); d = dens(o, J0); a = alpha(d)
        print(f, '|', h)
        print('  j    d_j          alpha_j')
        for j in d: print('  %2d  %.7f  %s' % (j, d[j], ('%.3f' % a[j]) if j in a else ''))
