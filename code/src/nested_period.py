"""Period detector: smallest P such that chi(n+P) == chi(n) for all n in [n0, N-P) with
N - n0 >= 3P (the periodic stretch covers at least three periods, so every comparison
spans two full periods) AND n0 <= N/2 (the stretch is at least half the window; this
rejects spurious short stretches). n0 = 1 + last n with chi(n) != chi(n+P). usage: nested_period.py file.bin"""
import sys, numpy as np
def detect(m, Pmax=None):
    N = len(m); Pmax = Pmax or N // 3
    for P in range(1, Pmax + 1):
        d = np.nonzero(m[:N - P] != m[P:])[0]
        n0 = int(d[-1]) + 1 if len(d) else 1
        if N - n0 >= 3 * P and n0 <= N // 2:
            return P, n0
    return None
if __name__ == '__main__':
    m = np.fromfile(sys.argv[1], dtype=np.uint8)
    print(sys.argv[1], detect(m))
