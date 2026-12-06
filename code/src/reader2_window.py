# Max density of an abstract set S (bi-infinite) with: for every n in S, |S ∩ [n-s-r+1, n-s]| <= 1.
# Karp maximum cycle mean on the shift graph, state = last w = s+r-1 bits (bit j = position n-1-j).
import sys
from fractions import Fraction as F
import numpy as np

def maxmean(s, r):
    w = s + r - 1
    V = 1 << w
    # window positions n-s-r+1..n-s  -> bits j = s-1 .. s+r-2 relative to n-1
    wmask = ((1 << r) - 1) << (s - 1)
    pop = np.array([bin(v & wmask).count('1') for v in range(V)])
    src, dst, wt = [], [], []
    for v in range(V):
        for bit in (0, 1):
            if bit and pop[v] > 1: continue
            u = ((v << 1) | bit) & (V - 1)
            src.append(v); dst.append(u); wt.append(bit)
    src = np.array(src); dst = np.array(dst); wt = np.array(wt, dtype=float)
    NEG = -1e18
    D = np.full((V + 1, V), NEG); D[0, :] = 0  # start anywhere
    for k in range(1, V + 1):
        cand = D[k - 1, src] + wt
        row = np.full(V, NEG); np.maximum.at(row, dst, cand); D[k] = row
    best = NEG
    for v in range(V):
        if D[V, v] <= NEG / 2: continue
        m = min((D[V, v] - D[k, v]) / (V - k) for k in range(V) if D[k, v] > NEG / 2)
        best = max(best, m)
    return F(best).limit_denominator(64)

for s in range(1, 7):
    row = []
    for r in range(1, 12 - s):
        if s + r - 1 > 10: continue
        mm = maxmean(s, r)
        row.append((r, str(mm), str(F(s + 1, r + 2 * s - 1)), str(F(s + 1, s + r))))
    print('s =', s, ' (r, window-max, (s+1)/(r+2s-1), (s+1)/(s+r)):', row)

def adm(S, s, r):
    S = set(S); return all(sum(1 for m in range(n - s - r + 1, n - s + 1) if m in S) <= 1 for n in S)
print('{0,3,4,5} s=2 r=3 admissible:', adm([0, 3, 4, 5], 2, 3))
# construction {0..s} + P Z, P = r+2s-1, checked on 6 periods
ok = all(adm([k * (r + 2 * s - 1) + j for k in range(6) for j in range(s + 1)], s, r)
         for s in range(1, 10) for r in range(1, 20))
print('construction admissible s<=9, r<=19:', ok)
