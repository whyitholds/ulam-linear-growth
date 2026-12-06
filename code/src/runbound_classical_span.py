#!/usr/bin/env python3
"""The least span c - a of three consecutive terms a < b < c of the classical start with a >= 6, up to LIMIT: its value, how many times
it is reached, and the first triple. usage: python3 runbound_classical_span.py TERMS.npy [LIMIT]   (TERMS.npy: the terms, int64; LIMIT default 60000)"""
import sys
import numpy as np
t = np.load(sys.argv[1]).astype(np.int64); lim = int(sys.argv[2]) if len(sys.argv) > 2 else 60000
t = t[t <= lim]
a, b, c = t[:-2], t[1:-1], t[2:]
m = a >= 6; span = (c - a)[m]; first = np.flatnonzero(m)[np.argmax(span == span.min())]
print(f'terms up to {lim}: {len(t)}; least span of three consecutive terms from 6 on: {span.min()}, reached {int((span == span.min()).sum())} times, first at ({a[first]}, {b[first]}, {c[first]})')
