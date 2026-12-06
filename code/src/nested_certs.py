"""For each s: generate to N (nested_gen), detect (P, n0), extract the certificate
R (classes mod P of the periodic part), E (members below n0), density |R|/P, and the
top Fourier line k/P of the periodic part (k in 1..P-1 maximizing |sum_{c in R} e(kc/P)|;
reported as the representative in (0, 1/2]). Writes out/certs.json.
usage: nested_certs.py smin smax N [out.json]"""
import sys, json, subprocess, numpy as np
from fractions import Fraction
from nested_period import detect
import os
BIN = os.environ.get('ULAM_BIN', '.')
smin, smax, N = map(int, sys.argv[1:4])
out = {}
for s in range(smin, smax + 1):
    f = f'out/s{s}.bin'
    subprocess.run(['nice', '-n', '19', os.path.join(BIN, 'nested_gen'), str(s), str(N), f], check=True, stderr=subprocess.DEVNULL)
    m = np.fromfile(f, dtype=np.uint8)
    P, n0 = detect(m)
    R = sorted({int(n % P) for n in range(n0, n0 + P) if m[n]})
    E = [int(n) for n in np.nonzero(m[:n0])[0]]
    k = np.arange(1, P); Ra = np.array(R)
    F = np.abs(np.exp(2j * np.pi * np.outer(k, Ra) / P).sum(1))
    kb = int(k[np.argmax(F + 0 * k)]); top = F.max()
    ties = sorted({min(int(x), P - int(x)) for x in k[np.abs(F - top) < 1e-9]})
    fr = Fraction(ties[0], P)
    out[s] = dict(s=s, N=N, P=P, n0=n0, R=R, E=E, density=str(Fraction(len(R), P)),
                  freq=str(fr), freq_float=float(fr), top_amp_over_R=float(top / len(R)),
                  ties=[str(Fraction(t, P)) for t in ties])
    print(s, P, n0, len(R), str(Fraction(len(R), P)), str(fr), round(float(fr), 5), 'ties', len(ties), 'E', len(E), E[-1] if E else None, flush=True)
json.dump(out, open(sys.argv[4] if len(sys.argv) > 4 else 'out/certs.json', 'w'))
