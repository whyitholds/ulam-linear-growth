# The closure's dropped term, measured on its own profile: c_eff(n) = lam[d](n) / (n d(n)^2), where
# lam[d](n) = 1/2 int_0^n d(m) d(n-m) dm = int_0^{pi/2} g(n sin^2 t) g(n cos^2 t) dt, g(x) = sqrt(x) d(x).
# c_eff = pi/2 exactly when g is constant (d ~ x^-1/2). Then re-solve lam = 1/2 ln(c_eff lam n), d = sqrt(lam/(c_eff n)),
# iterate c_eff on the new profile (stable: c_eff barely depends on d). Compare octave averages with the world to 2^30.
# usage: as run_reduced.sh runs it (a folder with code/read.py and the stored recursion): python3 grow_closure_refine.py [floor_mode: const|zero]
import math, sys
sys.path.insert(0, 'code'); from read import read, dens
mode = sys.argv[1] if len(sys.argv) > 1 else 'const'
X0 = 2.0 ** 12                      # below X0 the profile is not modelled (basis, early collapse)
def lam_fix(n, c):
    l = 10.0
    for _ in range(100): l = 0.5 * math.log(c * l * n)
    return l
def make_g(cfun):
    def g(x):
        if x < X0: return 0.0 if mode == 'zero' else g(X0)
        return math.sqrt(lam_fix(x, cfun(x)) / cfun(x))
    return g
def lam_conv(n, g, K=4000):         # midpoint rule in t; integrand bounded
    h = (math.pi / 2) / K
    return h * sum(g(n * math.sin((k + .5) * h) ** 2) * g(n * math.cos((k + .5) * h) ** 2) for k in range(K))
# c_eff on a log grid, interpolated in log2 n
grid = [j / 2 for j in range(26 if mode == 'const' else 32, 2 * 41)]   # log2 n = 13 (16 for 'zero') ... 40.5
cf = lambda x: math.pi / 2
for it in range(4):
    g = make_g(cf)
    tab = [(j, lam_conv(2 ** j, g) / (g(2 ** j) ** 2)) for j in grid]   # lam/(n d^2) = lam/g^2
    def cf(x, tab=tab):
        lx = math.log2(x)
        if lx <= tab[0][0]: return tab[0][1]
        for (a, ca), (b, cb) in zip(tab, tab[1:]):
            if lx <= b: return ca + (cb - ca) * (lx - a) / (b - a)
        return tab[-1][1]
    print('iter %d  c_eff/(pi/2) at 2^20, 2^28, 2^40: %.4f %.4f %.4f' % (it, cf(2**20) / (math.pi/2), cf(2**28) / (math.pi/2), cf(2**40) / (math.pi/2)))
def d_oct(j, c, K=400):
    lo = 2 ** j; return sum(math.sqrt(lam_fix(n, c(n)) / (c(n) * n)) for n in (lo + (k + .5) * lo / K for k in range(K))) / K
pi2 = lambda x: math.pi / 2
h, o = read('out/t_p06.txt'); d = dens(o, 11)
print('floor mode:', mode)
print(' j  measured     closure(pi/2)  ratio   refined(c_eff)  ratio   1-2ln2/ln(1.5*2^j)')
for j in range(20, 30):
    a, b = d_oct(j, pi2), d_oct(j, cf)
    print('%2d  %.4e   %.4e     %.3f   %.4e      %.3f   %.4f' % (j, d[j], a, d[j] / a, b, d[j] / b, 1 - 2 * math.log(2) / math.log(1.5 * 2 ** j)))
# variant 'basis' (with floor mode zero): the world's own members below X0 enter as pairs (b, n - b): lam = c_eff n d^2 + A0 d
if mode == 'zero':
    A0 = sum(o[j] for j in o if 2 ** (j + 1) <= X0)
    def d_solve(n):
        f = lambda dd: math.log(cf(n) * n * dd * dd + A0 * dd) - (cf(n) * n * dd * dd + A0 * dd) - math.log(dd)  # ln lam - lam - ln d
        lo, hi = 1e-9, 0.5                     # sparse root: f(lo) > 0 > f(hi)
        for _ in range(200):
            mid = math.sqrt(lo * hi)
            if f(mid) > 0: lo = mid
            else: hi = mid
        return lo
    print('basis variant, A0 = %d members below 2^12 (header: %s)' % (A0, h.split(' reached')[0]))
    for j in range(20, 30):
        lo = 2 ** j; b = sum(d_solve(lo + (k + .5) * lo / 100) for k in range(100)) / 100
        print('%2d  measured %.4e  refined+basis %.4e  ratio %.3f' % (j, d[j], b, d[j] / b))
    n = 1.5 * 2 ** 28; dd = d_solve(n); print('lam(mid 2^28) refined+basis %.3f' % (cf(n) * n * dd * dd + A0 * dd))
for J in (30, 40):
    print('alpha at 2^%d: closure %.4f  refined %.4f' % (J, 1 + math.log2(d_oct(J, pi2) / d_oct(J - 1, pi2)), 1 + math.log2(d_oct(J, cf) / d_oct(J - 1, cf))))
n = 1.5 * 2 ** 28; print('lam(mid 2^28): closure %.3f refined %.3f (measured 11.40, data/growth/r_decay_L2000_p0.6_s2000601.txt, pairs_r)' % (lam_fix(n, math.pi / 2), lam_fix(n, cf(n))))

# ---- extension: the expansion of Section 3 (GPT-6's, see the note's AI section) vs the closure's p(n) and octave means, and vs the 1971 recursion (out26.txt)
def ext_p(n):
    x = math.log(n); return math.sqrt(x / (math.pi * n)) * (1 + (math.log(x) + math.log(math.pi)) / (2 * x))
def ext_p_lead(n):
    x = math.log(n); return math.sqrt(x / (math.pi * n))
def ext_A(N):
    X = math.log(N); return 2 / math.sqrt(math.pi) * math.sqrt(N * X) * (1 + (math.log(X) + math.log(math.pi) - 2) / (2 * X))
def clos_p(n, c): return math.sqrt(lam_fix(n, c(n)) / (c(n) * n))
def oct_mean(fn, j, K=400):
    lo = 2 ** j; return sum(fn(lo + (k + .5) * lo / K) for k in range(K)) / K
rec_oct = {}; rec_pt = {}
for line in open('out26.txt'):
    t = line.split()
    if t and t[0] == 'oct': rec_oct[int(t[1])] = float(t[2]) / 2 ** int(t[1])
    if t and t[0] == 'PT': rec_pt[int(t[1])] = (float(t[3]), float(t[4]), float(t[5]))
print()
print('EXT1  point values at n = 2^j: recursion p, ext p (with corr), ext lead term, closure(pi/2), closure(c_eff);  rel. error vs recursion in %')
print(' j   p_rec        ext      lead      clos_pi2  clos_ceff')
for j in range(14, 26):
    n = 2 ** j; pr = rec_pt[j][0]; hp = ext_p(n); hl = ext_p_lead(n); c1 = clos_p(n, pi2); c2 = clos_p(n, cf)
    print('%2d  %.6e  %+7.3f  %+8.3f  %+8.3f  %+8.3f' % (j, pr, 100*(hp/pr-1), 100*(hl/pr-1), 100*(c1/pr-1), 100*(c2/pr-1)))
print('EXT1b  ext p(n)/closure(c_eff) p(n)  (pure formula vs formula; no recursion) at n = 2^j')
for j in (20, 24, 28, 30, 40, 60, 100):
    n = 2.0 ** j; print('%3d  ext/clos_ceff %.5f   ext/clos_pi2 %.5f' % (j, ext_p(n) / clos_p(n, cf) if j <= 40 else float('nan'), ext_p(n) / clos_p(n, pi2)))
print('EXT2  octave mean densities (2^j, 2^(j+1)]: recursion, ext p, ext A-difference, closure(pi/2), closure(c_eff); % vs recursion where the recursion exists, else vs closure(c_eff)')
print(' j   rec          ext_p     extA-diff   clos_pi2   clos_ceff   [ratios in %]')
for j in range(16, 30):
    r = rec_oct.get(j); hp = oct_mean(ext_p, j); ha = (ext_A(2 ** (j + 1)) - ext_A(2 ** j)) / 2 ** j; c1 = oct_mean(lambda n: clos_p(n, pi2), j, 100); c2 = oct_mean(lambda n: clos_p(n, cf), j, 100)
    ref = r if r else c2
    print('%2d  %s  %.4e %+7.3f  %+7.3f  %+7.3f  %+7.3f   (ref=%s)' % (j, ('%.4e' % r) if r else '   --    ', hp, 100*(hp/ref-1), 100*(ha/ref-1), 100*(c1/ref-1), 100*(c2/ref-1), 'rec' if r else 'clos_ceff'))
print('EXT3  A_N: recursion A(2^j) vs ext A formula')
for j in range(14, 26):
    N = 2 ** j; a = rec_pt[j][1]; print('%2d  A_rec %.4f  ext %.4f  err %+.4f %%  lead 2sqrt(NX/pi) err %+.3f %%' % (j, a, ext_A(N), 100*(ext_A(N)/a-1), 100*(2/math.sqrt(math.pi)*math.sqrt(N*math.log(N))/a-1)))
print('EXT4  ext expansions at 2^28, 2^30 and the ratio A/sqrt(N ln N):', ['%d: %.4f' % (j, ext_A(2.0**j)/math.sqrt(2.0**j*j*math.log(2))) for j in (20,24,28,30,40)])
print('EXT5  lambda(n): rec s_n at 2^j vs ext s=(1/2)(x+ln x+ln(pi/4)) vs closure(c_eff)')
for j in range(18, 26):
    n = 2 ** j; x = math.log(n); print('%2d  s_rec %.4f   ext-asym %.4f   clos_pi2 %.4f  clos_ceff %.4f' % (j, rec_pt[j][2], 0.5*(x+math.log(x)+math.log(math.pi/4)), lam_fix(n, math.pi/2), lam_fix(n, cf(n))))
