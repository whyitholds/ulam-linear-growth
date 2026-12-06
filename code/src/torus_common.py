"""Shared helpers of dia_count.py-style readings and of the figures. Deterministic, no randomness.
Places are EXACT for the rational line X/2^64 (X = round(x*2^64)): P(n) = n*X mod 2^64 (numpy uint64 wraps).
The folder of the bitsets u{a}_{b}.bits is $ULAM_BITS (default ./bits)."""
import os
from fractions import Fraction
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get('ULAM_BITS', './bits')
TWO64 = 2.0 ** 64
LO3 = np.uint64(6148914691236517205)    # floor(2^64/3): middle third is P > LO3 and P < HI3
HI3 = np.uint64(12297829382473034411)   # ceil(2*2^64/3)
N = 10_000_000

# lines: the two-line starts (table48.tsv, decade [1e6,1e7), columns beta_a, beta_b) and the one-line start U(7,15) (control99.tsv, beta1)
LINES = {
    (9, 17): (0.4430263893, 0.0576337046),
    (13, 17): (0.3837046031, 0.1167724487),
    (15, 19): (0.1326236361, 0.3677487502),
    (7, 15): (0.4304590635,),
    (7, 17): (0.1445322401,),
    (7, 19): (0.2872238107,),
}


def xint(x):
    return np.uint64(int(Fraction(x) * (1 << 64)) % (1 << 64))


def P(n, x):
    n = np.asarray(n, dtype=np.uint64)
    with np.errstate(over='ignore'):
        return n * xint(x)


def mid3(p):
    return (p > LO3) & (p < HI3)


def load_bits(a, b, n=N):
    path = os.path.join(DATA, f'u{a}_{b}.bits')
    raw = np.fromfile(path, dtype=np.uint8, count=(n + 1 + 7) // 8)
    return np.unpackbits(raw, bitorder='little')[:n + 1].astype(bool)


def _L(n):
    L = 1
    while L < 2 * (n + 1):
        L *= 2
    return L


def selfpairs(A):
    """number of unordered pairs {p, q}, p != q, both in A, p + q = n, for n = 0..len(A)-1 (FFT, rounded, error returned)"""
    n = len(A) - 1; L = _L(n)
    f = np.fft.rfft(A.astype(np.float64), L)
    c = np.fft.irfft(f * f, L)[:n + 1]; del f
    ci = np.rint(c).astype(np.int64); err = float(np.max(np.abs(c - ci))); del c
    k = np.arange(n + 1)
    diag = np.zeros(n + 1, np.int64); ev = (k % 2 == 0); diag[ev] = A[k[ev] // 2]
    r = ci - diag
    assert np.all(r % 2 == 0)
    return (r // 2).astype(np.int32), err


def crosspairs(A, B):
    """number of pairs (p in A, q in B), p + q = n (A, B disjoint => unordered pairs)"""
    n = len(A) - 1; L = _L(n)
    c = np.fft.irfft(np.fft.rfft(A.astype(np.float64), L) * np.fft.rfft(B.astype(np.float64), L), L)[:n + 1]
    ci = np.rint(c).astype(np.int64); err = float(np.max(np.abs(c - ci)))
    return ci.astype(np.int32), err


def corr(B, A):
    """C(e) = sum_m A(m) B(m + e), e = 0..len-1"""
    n = len(A) - 1; L = _L(n)
    c = np.fft.irfft(np.conj(np.fft.rfft(A.astype(np.float64), L)) * np.fft.rfft(B.astype(np.float64), L), L)[:n + 1]
    ci = np.rint(c).astype(np.int64); err = float(np.max(np.abs(c - ci)))
    return ci, err
