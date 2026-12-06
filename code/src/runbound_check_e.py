"""(e) cross-checks, independent of runbound_admissible_dp.py's Karp code.
1. Periodic brute force: every 0/1 word of period p <= PMAX, read as a periodic set, tested for the window
   condition of Lemma 1 (each 1 at n has <= 1 one in [n-s-r+1, n-s]); the best density found.
2. The local count W_T (nothing outside the window): max members of an admissible subset of [0, T-1],
   T = r + 2s - 1 — is it s + 1 (a local proof would exist) or more?
3. The construction {0, ..., s} + (r + 2s - 1)Z checked admissible.
4. Ulam worlds holding a run (s, r), r >= 3: max over windows of length T of count - (s+1)T/(r+2s-1)."""
import itertools
import random
from fractions import Fraction as F

import numpy as np

from ulamgen import generate


def adm_periodic(word, s, r):
    p = len(word)
    for n in range(p):
        if word[n]:
            c = sum(word[(n - k) % p] for k in range(s, s + r))
            if c > 1:
                return False
    return True


def best_periodic(s, r, PMAX):
    best = F(0)
    for p in range(1, PMAX + 1):
        for bits in itertools.product((0, 1), repeat=p):
            if bits[0] == 0:
                continue
            d = F(sum(bits), p)
            if d > best and adm_periodic(bits, s, r):
                best = d
    return best


def local_W(s, r, T):
    best = 0
    for bits in itertools.product((0, 1), repeat=T):
        k = sum(bits)
        if k <= best:
            continue
        ok = True
        for n in range(T):
            if bits[n]:
                c = sum(bits[n - k2] for k2 in range(s, s + r) if n - k2 >= 0)
                if c > 1:
                    ok = False
                    break
        if ok:
            best = k
    return best


def main():
    dp = {}
    for line in open("out_admissible_dp.txt"):
        f = line.split()
        s = int(line[2:4]); r = int(line[7:9])
        dp[(s, r)] = F(line.split("exact sup =")[1].split()[0])
    print("1. periodic brute force (period <= 16) vs the Karp table:")
    for (s, r) in [(1, 3), (1, 5), (2, 2), (2, 3), (2, 4), (3, 2), (3, 3), (3, 4), (4, 3), (2, 6), (4, 2), (5, 2)]:
        bp = best_periodic(s, r, 16)
        print(f"   s={s} r={r}: periodic best {bp}, Karp {dp[(s, r)]}, conj (s+1)/(r+2s-1) = {F(s+1, r+2*s-1)}  {'agree' if bp == dp[(s, r)] else 'DIFFER'}")
    print("2. local count W_T at T = r + 2s - 1 (nothing outside):")
    for (s, r) in [(1, 3), (1, 6), (2, 3), (2, 4), (3, 3), (3, 4), (2, 6)]:
        T = r + 2 * s - 1
        print(f"   s={s} r={r} T={T}: W_T = {local_W(s, r, T)}  (s+1 = {s+1})")
    print("3. the construction {0..s} + (r+2s-1)Z:")
    ok = True
    for s in range(1, 12):
        for r in range(1, 25):
            P = r + 2 * s - 1
            w = [1 if i <= s else 0 for i in range(P)]
            ok &= adm_periodic(w, s, r)
    print(f"   admissible for every s <= 11, r <= 24: {ok}")
    print("4. Ulam worlds holding a run (s, r>=3): max over windows of length T=1500 above 2(s+r) of count - (s+1)T/(r+2s-1):")
    random.seed(7)
    worst = []
    for t in range(60):
        s = random.randint(2, 10); r = random.randint(3, 25)
        ex = random.sample([x for x in range(1, s + r + 30) if not (s <= x < s + r)], random.randint(0, 3))
        B = list(range(s, s + r)) + ex
        mem = generate(B, 8000)
        P = np.concatenate([[0], np.cumsum(mem[1:].astype(np.int64))])
        T = 1500
        y0 = max(max(B), s + r) + 1
        ys = np.arange(y0, 8000 - T + 2)
        cmax = int((P[ys + T - 1] - P[ys - 1]).max())
        worst.append((float(cmax - F(s + 1, r + 2 * s - 1) * T), s, r, sorted(ex), cmax))
    worst.sort(reverse=True)
    print(f"   largest excess {worst[0]}; excess > 0 in {sum(1 for w in worst if w[0] > 0)} of 60")
    print(f"   proved bound (s+1)/(s+r) exceeded by count - (s+1)T/(s+r) > s+1: {sum(1 for (e, s, r, ex, c) in worst if c - (s+1)*T/(s+r) > s + 1)}")


if __name__ == "__main__":
    main()
