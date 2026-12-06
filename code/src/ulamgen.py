"""The rule from its definition: a finite basis B is declared; above max B, n is a
member iff it has EXACTLY ONE representation n = x + y, x < y, both members (< n).
Returns a boolean numpy array mem[0..N]."""
import numpy as np


def generate(B, N):
    B = sorted(set(B))
    mem = np.zeros(N + 1, dtype=bool)
    cnt = np.zeros(N + 1, dtype=np.int64)  # representations by pairs x < y found so far
    members = []
    top = B[-1]
    for n in range(1, N + 1):
        if n <= top:
            is_m = n in B
        else:
            is_m = cnt[n] == 1
        if is_m:
            mem[n] = True
            if members:
                arr = np.asarray(members, dtype=np.int64) + n  # pairs {x, n}, x < n
                arr = arr[arr <= N]
                cnt[arr] += 1
            members.append(n)
    return mem


def generate_slow(B, N):
    """Independent brute-force recount (for small N): counts pairs directly."""
    B = set(B)
    top = max(B)
    S = []
    Sset = set()
    for n in range(1, N + 1):
        if n <= top:
            ok = n in B
        else:
            reps = sum(1 for x in S if x < n - x and (n - x) in Sset)
            ok = reps == 1
        if ok:
            S.append(n)
            Sset.add(n)
    mem = np.zeros(N + 1, dtype=bool)
    mem[S] = True
    return mem


if __name__ == "__main__":
    m = generate([1, 2], 100)
    print([i for i in range(101) if m[i]])
