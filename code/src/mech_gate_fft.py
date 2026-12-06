# gate_fft.py NAME E — exact FFT recount of representations from the member list; membership (n > L: exactly one unordered pair of
# distinct members) vs the stored list; then RED: one member removed from the recount list.
import sys, numpy as np
name, E = sys.argv[1], int(sys.argv[2]); L = 2000
cap = 2**E
mem = np.fromfile('w/%s.members' % name, dtype=np.uint32).astype(np.int64)
mem = mem[mem <= cap]
def recount(ml):
    f = np.zeros(2*cap, dtype=np.float64); f[ml] = 1.0
    F = np.fft.rfft(f); c = np.fft.irfft(F*F, 2*cap); del F
    c = np.rint(c[:cap+1]).astype(np.int64)
    half = np.zeros(cap+1, dtype=np.int64)
    ev = ml[(ml*2 <= cap)]; half[2*ev] = 1
    r = (c - half) // 2           # unordered pairs of DISTINCT members
    assert np.all((c - half) % 2 == 0)
    return r
stored = np.zeros(cap+1, dtype=bool); stored[mem] = True
def fails(ml):
    r = recount(ml); n = np.arange(cap+1)
    pred = (r == 1) & (n > L)
    pred[1:L+1] = stored[1:L+1]          # basis declared (compared to itself: the cut basis is part of the stored list)
    pred[0] = False
    return int(np.sum(pred != stored))
f0 = fails(mem)
mem2 = np.delete(mem, len(mem)//2)       # RED: one (mid-list) member removed from the recount
f1 = fails(mem2)
print('world', name, 'to 2^%d' % E, 'members', len(mem), 'failures', f0, '| RED (member %d removed) failures' % mem[len(mem)//2], f1)
