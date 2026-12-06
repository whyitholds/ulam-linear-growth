"""The tilt's own profile (Section 4.1): for the weights w(n) = 1 + a cos(2 pi theta0 n) on [1, L] (a set tilted towards zero keeps n
with probability p w(n)), the normalised coefficient C(f) = sum w(n) e^{2 pi i f n} / sum w(n), read at f = theta0 + d/L.
Prints, for every theta0 and a of Section 4.1 (L = 2000), the largest real part over the outer band OUT of offsets |d| and the
smallest over the inner band IN; the gates: Re C < 0 on OUT, Re C > 0 on IN, for every theta0 and a. Exact sums, no sampling.
usage: python3 -B tilt_profile.py [RED]   (RED: the sign of the tilt flipped, w(n) = 1 - a cos; the OUT gate must then fail)"""
import math, sys
L = 2000
THETAS = [0.05, 0.10, 0.15, 0.20, 0.25, 0.2718, 0.3141, 0.3333, 0.3819, 0.40926, 0.45, 0.49]
AS = [0.6, 0.9]
OUT = [d / 100 for d in range(55, 96)]   # 0.55 .. 0.95
IN = [d / 100 for d in range(0, 46)]     # 0 .. 0.45
s = -1 if (len(sys.argv) > 1 and sys.argv[1] == 'RED') else 1
def re_c(t, a, f):
    num = den = 0.0
    for n in range(1, L + 1):
        w = 1 + s * a * math.cos(2 * math.pi * t * n)
        num += w * math.cos(2 * math.pi * f * n); den += w
    return num / den
ok = True
for t in THETAS:
    for a in AS:
        o = [re_c(t, a, t + sg * d / L) for d in OUT for sg in (1, -1)]
        i = [re_c(t, a, t + sg * d / L) for d in IN for sg in (1, -1)]
        print('theta0 %-7s a %.1f  max Re on |d|L in [0.55, 0.95]: %+.4f   min Re on |d|L in [0, 0.45]: %+.4f' % (t, a, max(o), min(i)))
        ok = ok and max(o) < 0 and min(i) > 0
print('GATE: Re C < 0 at every offset 0.55/L to 0.95/L and > 0 within 0.45/L, for all 12 theta0 and both a:', 'PASS' if ok else 'FAIL')
sys.exit(0 if ok else 1)
