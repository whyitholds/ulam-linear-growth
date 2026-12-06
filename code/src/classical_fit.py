"""Fits the line of the classical start from its terms: theta maximising |sum over the members a of exp(2 pi i a theta)|, started at
Steinerberger's printed alpha = 2.5714474995 (theta = alpha / 2 pi) and found by a local search: bisection on the sign of the derivative
of |sum|^2 in a bracket of +-3e-9 around the start (the peak is about 1e-7 wide). theta is an integer X / 2^64, so the places
P(n) = n X mod 2^64 are exact (uint64 wraps). usage: from classical_fit import fit_theta, places"""
import math
import numpy as np
TWO64 = 1 << 64
ALPHA0 = 2.5714474995


def _phase(a, X):
    with np.errstate(over='ignore'):
        return (a.astype(np.uint64) * np.uint64(X)).astype(np.float64) / 2.0 ** 64


def _g(a, X):
    ph = 2 * math.pi * _phase(a, X); e = np.exp(1j * ph)
    Z = e.sum(); Zp = (1j * 2 * math.pi * a * e).sum()
    return float((np.conj(Z) * Zp).real), float(abs(Z))


def fit_theta(members, alpha0=ALPHA0, width=3e-9):
    a = np.asarray(members, dtype=np.int64)
    X0 = int(round(alpha0 / (2 * math.pi) * TWO64)); w = int(width * TWO64)
    lo, hi = X0 - w, X0 + w
    glo, _ = _g(a, lo); ghi, _ = _g(a, hi)
    assert glo > 0 > ghi, ('no maximum of |sum| in the bracket', glo, ghi)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if _g(a, mid)[0] > 0: lo = mid
        else: hi = mid
    return lo, _g(a, lo)[1] / len(a)          # X, and |sum|/count at the maximum


def places(n, X):
    n = np.asarray(n, dtype=np.uint64)
    with np.errstate(over='ignore'):
        return n * np.uint64(X)


def window(p):
    return (p > np.uint64(TWO64 // 3)) & (p < np.uint64(-(-2 * TWO64 // 3)))
