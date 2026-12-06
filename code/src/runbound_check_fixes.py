"""Further checks, from the definition.
(1) the RED: U(1,2), run 1..4, n = 6 — window [2,5] holds three members, 6 is a member; the collision
    types (i) n = 2m, (ii) n = 2m', (iii) m + m' = n, counted over all members n of many worlds when the
    hypothesis m, m' > s+r-1 is dropped — each type must occur, and none when it is kept.
(4) the exact list for B = {1..r}, r = 6..40; the list at s = 2, r = 9 .. 20 (three terms kP-9, kP-7, kP-6);
    the density (m+1)/(11m-4) at L = 8m-2, m = 4..8 (count over whole periods from s = 5L+8m-8)."""
import sys

import numpy as np

from ulamgen import generate

bad = []
mem = generate([1, 2], 50)
win = [x for x in range(2, 6) if mem[x]]
print(f"(1) U(1,2): 6 member={bool(mem[6])}; members in window [2,5] = {win}")
if not (mem[6] and win == [2, 3, 4]):
    bad.append("reader RED")

types = {"i": 0, "ii": 0, "iii": 0}
kept_viol = 0
for B in ([1, 2], [1, 2, 3, 4, 5, 6], [1, 2, 3, 4, 5, 6, 7, 8, 9, 10], [2, 3, 4, 5, 6, 7], [3, 4, 5, 6, 7, 8, 9]):
    mem = generate(B, 3000)
    run = []
    s = min(i for i in range(1, 3001) if mem[i])
    r = 0
    while mem[s + r]:
        r += 1
    for n in np.nonzero(mem)[0]:
        n = int(n)
        if n <= max(B):
            continue
        W = [m for m in range(max(1, n - s - r + 1), n - s + 1) if mem[m]]
        for a in range(len(W)):
            for b in range(a + 1, len(W)):
                m, mp = W[a], W[b]
                x, xp = n - m, n - mp
                if m > s + r - 1:
                    kept_viol += 1  # Lemma 1 says impossible
                if m == x:
                    types["i"] += 1
                if mp == xp:
                    types["ii"] += 1
                if m == xp:
                    types["iii"] += 1
print(f"(1) pairs of window members at member n, hypothesis dropped: collision counts {types}; with hypothesis kept: {kept_viol} pairs")
if kept_viol or min(types.values()) == 0:
    bad.append("collisions")

ok = []
for r in range(6, 41):
    M = r + 1
    N = 30 * M
    mem = generate(list(range(1, r + 1)), N)
    want = {2 * M - 4, 2 * M - 2, 3 * M - 4, 3 * M - 2, 4 * M - 4, 4 * M - 2}
    want |= {k * M - d for k in range(5, N // M + 2) for d in (3, 2) if k * M - d <= N}
    got = {int(i) for i in np.nonzero(mem)[0] if i > r}
    ok.append(got == want)
print(f"(4) the list exact for B = 1..r, r = 6..40, to 30(r+1): {all(ok)}")
if not all(ok):
    bad.append("list_B1r")

ok = []
for L in range(9, 21):
    P = L + 4
    N = 30 * P
    mem = generate(list(range(2, 2 + L)), N)
    want = {2 * L, 2 * L + 1, 2 * L + 2} | {k * P - d for k in range(3, N // P + 2) for d in (9, 7, 6) if k * P - d <= N}
    got = {int(i) for i in np.nonzero(mem)[0] if i > L + 1}
    ok.append(got == want)
print(f"(4) the list exact for s = 2, L = 9..20: {all(ok)}; density at L = 9: 3/13")
if not all(ok):
    bad.append("list_s2")

ok = []
for m in range(4, 9):
    L = 8 * m - 2
    P = L + 3 * m - 2
    s0 = 5 * L + 8 * m - 8
    mem = generate(list(range(m, m + L)), s0 + 12 * P)
    cnts = [int(mem[s0 + j * P: s0 + (j + 1) * P].sum()) for j in range(12)]
    ok.append(P == 11 * m - 4 and all(c == m + 1 for c in cnts))
print(f"(4) the density at L = 8m-2, m = 4..8: P = 11m-4 and m+1 terms in each of 12 periods from s: {all(ok)}")
if not all(ok):
    bad.append("density_8m2")

print("FAILURES:", bad)
sys.exit(1 if bad else 0)
