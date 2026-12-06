"""Formula-in-s readings over out/certs.json (s = 2..50) and optional out/certs_fresh.json.
 F1 |R| = floor((P+1)/3) and P mod 3 != 1
 F2 R = k^{-1} I mod P, I an interval [a, a+|R|-1], k = top line numerator (gcd(k,P)=1)
 F3 k = (P - rho)/2, rho = number of same-parity runs per period  (alpha = 1/2 - rho/(2P))
 F4 the start: A below 6s+8 is exactly [1, 2s+2], then evens 2s+4 .. 4s+4 (s+1 terms), then odds 4s+7 .. 6s+7 (s+1 terms)
 F5 lambda = P/rho = 1/(1-2 alpha): linear fit on s = 4..25, residuals on s = 26..50 and on fresh s"""
import json, sys, numpy as np, math
from fractions import Fraction
def runs_per_period(R, P):
    S = set(R); m = sorted(R); g = [(m[(i+1) % len(m)] - m[i]) % P for i in range(len(m))]
    return sum(1 for x in g if x != 2)
def read(C):
    rows = []
    for s in sorted(C, key=int):
        c = C[s]; s = int(s); P, R, E, n0 = c['P'], c['R'], c['E'], c['n0']
        f = Fraction(c['freq']); k = f.numerator * (P // f.denominator)
        F1 = len(R) == (P + 1) // 3 and P % 3 != 1
        img = sorted((k * r) % P for r in R); I = set(img)
        a = [x for x in I if (x - 1) % P not in I]
        F2 = math.gcd(k, P) == 1 and len(a) == 1
        rho = runs_per_period(R, P); F3 = (P - rho) == 2 * k
        Rs = set(R); Aset = set(E) | {n for n in range(n0, 6*s+8) if n % P in Rs}      # the sequence below 6s+8, from the certificate
        blk = set(range(1, 2*s+3)) | set(range(2*s+4, 4*s+5, 2)) | set(range(4*s+7, 6*s+8, 2))
        F4 = {n for n in Aset if n <= 6*s+7} == blk
        rows.append(dict(s=s, P=P, k=k, rho=rho, a=a[0] if a else None, L=len(R), F1=F1, F2=F2, F3=F3, F4=F4, lam=Fraction(P, rho)))
    return rows
if __name__ == '__main__':
    rows = read(json.load(open('out/certs.json')))
    for f in sys.argv[1:]: rows += read(json.load(open(f)))
    for r in rows:
        print(r['s'], r['P'], 'k', r['k'], 'rho', r['rho'], 'a', r['a'], '(P/3=%.2f)' % (r['P']/3), 'F1', r['F1'], 'F2', r['F2'], 'F3', r['F3'], 'F4', r['F4'], 'lam', r['lam'], '=%.3f' % float(r['lam']))
    fit = [r for r in rows if 4 <= r['s'] <= 25]
    A = np.polyfit([r['s'] for r in fit], [float(r['lam']) for r in fit], 1)
    print('fit lambda = %.4f s + %.4f on s=4..25' % tuple(A))
    for lo, hi in ((4, 25), (26, 50), (51, 10**9)):
        sel = [r for r in rows if lo <= r['s'] <= hi]
        if sel:
            res = [float(r['lam']) - (A[0] * r['s'] + A[1]) for r in sel]
            res2 = [float(r['lam']) - (2.5 * r['s'] + 4) for r in sel]
            print(f's={lo}..{min(hi, max(r["s"] for r in sel))}: n={len(sel)} max|res| fit {max(map(abs, res)):.3f}; vs (5s+8)/2: max|res| {max(map(abs, res2)):.3f} mean {np.mean(res2):+.3f}')
    print('all F1..F4:', all(r['F1'] and r['F2'] and r['F3'] and r['F4'] for r in rows), [ (r['s'],[k for k in ('F1','F2','F3','F4') if not r[k]]) for r in rows if not (r['F1'] and r['F2'] and r['F3'] and r['F4'])])
