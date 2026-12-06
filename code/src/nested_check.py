"""The Periodicity Lemma's finite conditions (the Periodicity Lemma), checked for a certificate
(s, P, n0, R, E). Independent of nested_gen.c: it builds A_cert from the certificate only.
  A_cert = E  u  { n >= n0 : n mod P in R },  E subset [1, n0), 1, 2 in E.
  N*     = max( 2*(n0 + (s+1)*P), 2*max(E) + 1, n0 + max(E) + 1 ).
  (B) base: for every 3 <= n < N*,  n in A_cert  <=>  1 <= r_cert(n) <= s,
      r_cert(n) = #{a<b in A_cert, a+b=n} (both automatically < n).
  (C) classes: for every c in Z_P, with S = R+R mod P (doubles included) and
      f(c) = #{e in E : (c-e) mod P in R}:
        c in R      =>  c not in S  and  1 <= f(c) <= s
        c not in R  =>  c in S  or  f(c) = 0  or  f(c) > s
Returns (ok, reason)."""
import numpy as np
def check(s, P, n0, R, E):
    R = sorted(set(int(c) % P for c in R)); E = sorted(set(int(e) for e in E))
    if not E or E[0] != 1 or 2 not in E or E[-1] >= n0 or min(E) < 1:
        return False, 'E malformed (must contain 1,2 and lie in [1,n0))'
    mE = E[-1]
    Ns = max(2 * (n0 + (s + 1) * P), 2 * mE + 1, n0 + mE + 1)
    chi = np.zeros(Ns, dtype=np.int64); chi[E] = 1
    inR = np.zeros(P, dtype=bool); inR[R] = True
    tail = np.arange(n0, Ns); chi[tail[inR[tail % P]]] = 1
    # r(n) for all n < Ns: (#ordered pairs a+b=n with a,b in A) minus diagonal, halved
    L = 1 << int(np.ceil(np.log2(2 * Ns)))
    F = np.fft.rfft(chi.astype(float), L)
    conv = np.fft.irfft(F * F, L)[:Ns]
    ci = np.rint(conv).astype(np.int64)
    if np.max(np.abs(conv - ci)) > 0.2: return False, 'fft precision'
    diag = np.zeros(Ns, dtype=np.int64); h = np.arange(Ns // 2 + 1); h = h[2 * h < Ns]; diag[2 * h] = chi[h]
    r = (ci - diag) // 2
    n = np.arange(3, Ns)
    want = (r[n] >= 1) & (r[n] <= s)
    bad = np.nonzero(want != (chi[n] == 1))[0]
    if len(bad): return False, f'base fails at n={int(n[bad[0]])} (r={int(r[n[bad[0]]])}, in A_cert={int(chi[n[bad[0]]])})'
    S = np.zeros(P, dtype=bool)
    for a in R:
        S[(a + np.array(R)) % P] = True
    Ea = np.array(E)
    for c in range(P):
        f = int(inR[(c - Ea) % P].sum())
        if inR[c]:
            if S[c]: return False, f'class {c} in R but in R+R (not sum-free)'
            if not (1 <= f <= s): return False, f'class {c} in R with f={f}'
        else:
            if not (S[c] or f == 0 or f > s): return False, f'class {c} off R, not in R+R, f={f} in [1,s]'
    return True, f'N*={Ns}'
