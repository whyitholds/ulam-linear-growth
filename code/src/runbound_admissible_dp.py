"""The exact largest density of an infinite 0/1 sequence obeying the WINDOW CONDITION of Lemma 1
for the run R = {s, ..., s+r-1}: every 1 at position n has at most one 1 in [n-s-r+1, n-s].
Max cycle mean over the de Bruijn-type graph on the
last w = s+r-1 bits, by Karp's algorithm, exact in fractions. Compared with (s+1)/(s+r)."""
import sys
from fractions import Fraction as F

import numpy as np


def max_density(s, r):
    w = s + r - 1
    V = 1 << w
    # state bit j (0-based) = value at position n-1-j ; appending bit b gives state ((st << 1) | b) & mask
    mask = V - 1
    # window positions n-s .. n-s-r+1  ->  bits j = s-1 .. s+r-2
    wmask = ((1 << r) - 1) << (s - 1)
    pop = np.array([bin(st & wmask).count("1") for st in range(V)], dtype=np.int64)
    NEG = -10 ** 9
    # Karp: D[k][v] = max weight of a walk of exactly k edges ending at v (from any start, D[0] = 0)
    D = [np.zeros(V, dtype=np.int64)]
    sts = np.arange(V)
    for k in range(1, V + 1):
        prev = D[-1]
        cur = np.full(V, NEG, dtype=np.int64)
        for b in (0, 1):
            nxt = ((sts << 1) | b) & mask
            val = prev + b
            if b == 1:
                val = np.where(pop[sts] <= 1, val, NEG)  # the 1 at n needs <= 1 one in its window
            np.maximum.at(cur, nxt, val)
        D.append(cur)
    Dm = np.stack(D)  # (V+1) x V
    Dn = Dm[V].astype(float)
    ks = np.arange(V)
    valid = Dm[:V] > NEG // 2
    q = (Dn[None, :] - Dm[:V].astype(float)) / (V - ks)[:, None]
    q = np.where(valid, q, np.inf)
    worst = q.min(axis=0)
    worst = np.where(Dm[V] > NEG // 2, worst, -np.inf)
    best = F(float(worst.max())).limit_denominator(V)
    return best


if __name__ == "__main__":
    cap = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    for s in range(1, cap):
        for r in range(1, cap - s + 1):
            if s + r - 1 > cap - 1:
                continue
            d = max_density(s, r)
            b = F(s + 1, s + r)
            c = F(s + 1, r + 2 * s - 1)
            print(f"s={s:2d} r={r:2d}  exact sup = {str(d):7s}  (s+1)/(s+r) = {str(b):7s}  {'EQUAL' if d == b else ('BELOW' if d < b else 'ABOVE!!')}   (s+1)/(r+2s-1) = {str(c):7s} {'=' if d == c else 'differs'}")
