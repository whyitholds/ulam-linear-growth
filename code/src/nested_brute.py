"""Independent O(N^2) generator straight from the definition (python, no saturation);
compares with nested_gen.c's output on [0, N). usage: nested_brute.py N s1 s2 ..."""
import sys, numpy as np
N = int(sys.argv[1])
for s in map(int, sys.argv[2:]):
    A = [1, 2]; mem = {1, 2}
    for n in range(3, N):
        r = sum(1 for a in A if 2 * a < n and (n - a) in mem)
        if 1 <= r <= s: A.append(n); mem.add(n)
    m = np.fromfile(f'out/s{s}.bin', dtype=np.uint8)[:N]
    print(s, 'brute==gen on [0,%d):' % N, list(np.nonzero(m)[0]) == A)
