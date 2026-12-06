# convolution check: recount every integer's pairs of distinct members directly (FFT) from the member list,
# and test the rule: n <= L member iff in the basis (taken from the list), n > L member iff exactly one pair.
# usage: python3 check_conv.py members.bin N L [red]
import sys, numpy as np
f, N, L = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); red = len(sys.argv) > 4
m = np.fromfile(f, dtype=np.uint32).astype(np.int64); m = m[m <= N]
if red:
    late = m[m > L]; drop = late[len(late) // 2]; m = m[m != drop]; print('RED: removed member', drop)
ind = np.zeros(N + 1); ind[m] = 1
sz = 1 << int(np.ceil(np.log2(2 * N + 2)))
conv = np.rint(np.fft.irfft(np.fft.rfft(ind, sz) ** 2, sz)[:N + 1]).astype(np.int64)
sq = np.zeros(N + 1, dtype=np.int64); half = m[2 * m <= N]; sq[2 * half] = 1
r = (conv - sq) // 2                       # unordered pairs of distinct members
n = np.arange(N + 1); ism = ind.astype(bool)
above = n > L
fail = np.nonzero(above & (ism != (r == 1)))[0]
print('N', N, 'L', L, 'members', len(m), 'checked n in (L,N]:', int(above.sum()), 'failures', len(fail), 'first', fail[:5].tolist())
