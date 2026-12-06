# mean-field closure of the sparse regime (mine, unread): r(n) ~ Poisson(lam(n)), member density d(n) = lam*exp(-lam),
# and lam(n) = (1/2) * int_0^n d(m) d(n-m) dm ~= c * n * d(n)^2 with c = B(1/2,1/2)/2 = pi/2 for d ~ m^(-1/2).
# => lam = (1/2) ln(c*lam*n), d = sqrt(lam/(c n)). No fitted parameter. Compared with the measured decaying curve.
import math, sys
from grow_read import read, dens, alpha
def lam_of(n, c):
    l = 10.0
    for _ in range(100): l = 0.5 * math.log(c * l * n)
    return l
def d_oct(j, c, K=2000):   # octave average of d over (2^j, 2^(j+1)]
    lo = 2 ** j; s = 0
    for k in range(K):
        n = lo + (k + 0.5) * lo / K; s += math.sqrt(lam_of(n, c) / (c * n))
    return s / K
h, o = read(sys.argv[1] if len(sys.argv) > 1 else 'out/t_p06.txt'); d = dens(o, 11); a = alpha(d)
c = math.pi / 2
print(' j   measured(p0.6,L2000)  closure c=pi/2   ratio   alpha_meas  alpha_closure  lam(mid)')
prev = None
for j in range(18, 30):
    p = d_oct(j, c); ap = (1 + math.log2(p / prev)) if prev else float('nan'); prev = p
    print('%2d   %.4e            %.4e       %.3f   %s       %.3f          %.2f' % (j, d[j], p, d[j] / p, ('%.3f' % a[j]) if j in a else '  -  ', ap, lam_of(1.5 * 2 ** j, c)))
for J in (40, 60, 100):
    p1, p2 = d_oct(J, c, 200), d_oct(J + 1, c, 200); print('closure alpha at 2^%d: %.4f' % (J, 1 + math.log2(p2 / p1)))
