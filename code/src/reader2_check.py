# Checks written from the rule's definition only.
import itertools, sys
from fractions import Fraction as F

def gen(B, N):
    """Members <= N: B declared; n > max B is a member iff exactly one pair x<y, x+y=n, both members."""
    B = sorted(set(B)); mB = B[-1]
    isA = bytearray(N + 1)
    for b in B:
        if b <= N: isA[b] = 1
    mem = [b for b in B if b <= N]
    for n in range(mB + 1, N + 1):
        c = 0
        for x in mem:
            if 2 * x >= n: break
            if isA[n - x]:
                c += 1
                if c > 1: break
        if c == 1:
            isA[n] = 1; mem.append(n)
    return isA, mem

def brute(B, N):  # independent slow pair count
    A = set(B)
    for n in range(max(B) + 1, N + 1):
        reps = {(x, n - x) for x in A for y in [n - x] if x < y and y in A}
        if len(reps) == 1: A.add(n)
    return sorted(a for a in A if a <= N)

def prefix_run(isA):
    r = 0
    while r + 1 < len(isA) and isA[r + 1]: r += 1
    return r

out = []
def say(*a):
    s = ' '.join(str(x) for x in a); out.append(s); print(s)

# 0. generator gate
_, U = gen([1, 2], 120)
say('U(1,2) to 120:', U)
for B in ([1, 2], [1, 2, 3, 4, 5], [1, 3, 4, 9], [2, 5, 6, 7, 8, 30]):
    assert gen(B, 500)[1] == brute(B, 500), B
say('gate: fast == brute on 4 bases to 500')

# 1. Exhaustive: all B with 1 in B, B in [1,12]; Theorem 1 (all triples a<b<c consecutive, a>r, c>maxB),
#    Lemma 1 for every maximal run, Corollary 3 interval count for every maximal run.
N = 400
th_fail = l1_fail = c3_fail = 0; tight = 0; worlds = 0
for mask in range(1 << 11):
    B = [1] + [k + 2 for k in range(11) if mask >> k & 1]
    isA, mem = gen(B, N); worlds += 1
    r = prefix_run(isA); mB = max(B)
    for a, b, c in zip(mem, mem[1:], mem[2:]):
        if a > r and c > mB:
            if c - a < r + 1: th_fail += 1
            if c - a == r + 1: tight += 1
    # maximal runs
    runs = []; i = 1
    while i <= N:
        if isA[i]:
            j = i
            while j + 1 <= N and isA[j + 1]: j += 1
            runs.append((i, j - i + 1)); i = j + 1
        else: i += 1
    for (s, rr) in runs:
        if s + rr - 1 > N // 3: continue
        for n in mem:
            if n <= mB: continue
            lo, hi = n - s - rr + 1, n - s
            cnt = sum(1 for m in range(max(lo, s + rr), hi + 1) if isA[m])
            if cnt > 1: l1_fail += 1
        y0 = max(mB, s + rr - 1) + 1
        for y in range(y0, N - s - rr + 2):
            if sum(isA[y:y + s + rr]) > s + 1: c3_fail += 1
say(f'exhaustive B∋1 in [1,12] ({worlds} worlds, N={N}): Thm1 fails {th_fail}, tight triples {tight}; Lemma1 fails {l1_fail}; Cor3 fails {c3_fail}')

# 2. REDs
isA, mem = gen([1, 2], 50)
say('a=r RED U(1,2) r=4: triples with a=4:', [(a, b, c) for a, b, c in zip(mem, mem[1:], mem[2:]) if a == 4])
isA, mem = gen([1, 2, 3, 37, 38, 39], 45)
say('c>maxB RED B={1,2,3,37,38,39}: prefix r =', prefix_run(isA), 'members 30..45:', [m for m in mem if m >= 30])
isA, mem = gen([1, 2, 3, 4, 5], 40)
say('B={1..5} members:', mem)

# 3. Corollary 2 on U(1,2) to 20000
isA, mem = gen([1, 2], 20000)
bad = [(a, b, c) for a, b, c in zip(mem, mem[1:], mem[2:]) if a >= 6 and c - a < 5]
say('Cor2 U(1,2) to 20000: triples a>=6 with span<5:', len(bad), '; min span (a>=6):',
    min(c - a for a, b, c in zip(mem, mem[1:], mem[2:]) if a >= 6))

# 4. exact list, B={1..r}
okT = []
for r in range(5, 41):
    M = r + 1; Nn = 40 * M + 200
    isA, mem = gen(list(range(1, r + 1)), Nn)
    early = [2*M-4, 2*M-2, 3*M-4, 3*M-2, 4*M-4, 4*M-2]
    late = [x for k in range(5, Nn // M + 2) for x in (k*M-3, k*M-2) if x <= Nn]
    ok = [m for m in mem if m > r] == early + late
    win = {sum(isA[y:y + M]) for y in range(Nn // 2, Nn - M + 2)}
    okT.append((r, ok, sorted(win)))
say('list for B=1..r (r, matches, window counts second half):', okT[:3], '... all r>=6 match:',
    all(o for r, o, w in okT if r >= 6), 'all windows {2}:', all(w == [2] for r, o, w in okT if r >= 6))
for r in (2, 3, 4):
    isA, mem = gen(list(range(1, r + 1)), 2000)
    say(f'B=1..{r} equals U(1,2) to 2000:', mem == gen([1, 2], 2000)[1])

# 5. starts {s..s+r-1}
def tail_density(s, r, periods=6):
    P = r + 3 * s - 2
    Nn = 5 * r + 8 * s + 20 * P
    isA, mem = gen(list(range(s, s + r)), Nn)
    counts = {sum(isA[y:y + P]) for y in range(Nn - 6 * P, Nn - P + 2)}
    return P, counts
for (s, r) in [(2, 9), (2, 14)] + [(m, 8 * m - 2) for m in range(4, 9)]:
    P, cnt = tail_density(s, r)
    say(f'seed s={s} r={r}: P={P}, per-P counts {cnt}, density {F(s+1, P)}, vs 2/(r+1)={F(2, r+1)}, Cor3 {F(s+1, s+r)}')

say('(s-1)(r-5)>0 identity check:', all(((F(s+1, r+3*s-2) > F(2, r+1)) == ((s-1)*(r-5) > 0))
                                        for s in range(1, 30) for r in range(1, 60)))
