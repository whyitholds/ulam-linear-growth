#!/usr/bin/env python3
"""Replays one stored run of grow.c up to the top complete doubling of the stored file, with the cap set by height (not by
time), and compares every line except the header and the 'partial' lines (and a 'pairs_r' line the stored file does not have).
The replay is exact: the counts per doubling, the gaps, the parents and the pair counts are functions of the seed and the cap.
usage: python3 grow_replay.py GROW_BINARY STORED_FILE [SEED_DELTA]
  SEED_DELTA (default 0) is added to the seed: a RED, the comparison must then fail.   exit 0 = equal, 1 = differs."""
import sys, subprocess, re
binary, stored = sys.argv[1], sys.argv[2]
delta = int(sys.argv[3]) if len(sys.argv) > 3 else 0
lines = open(stored).read().split('\n')
h = lines[0].split()
assert h[0] == 'world', h
L, p, seed = h[h.index('L') + 1], h[h.index('p') + 1], int(h[h.index('seed') + 1])
top = max(int(l.split()[1]) for l in lines if l.startswith('oct '))
out = subprocess.run([binary, 'world', L, p, str(seed + delta), str(top + 1), '1000000'], capture_output=True, text=True, check=True).stdout
keep = lambda ls, drop_pairs: [l for l in ls if l and not l.startswith(('world', 'partial')) and not (drop_pairs and l.startswith('pairs_r'))]
has_pairs = any(l.startswith('pairs_r') for l in lines)
a, b = keep(out.split('\n'), not has_pairs), keep(lines, False)
ok = a == b
print(f"{'EQUAL' if ok else 'DIFFERS'}  {stored.split('/')[-1]}  L={L} p={p} seed={seed + delta} cap=2^{top + 1}  lines {len(b)}")
if not ok:
    for x, y in zip(a, b):
        if x != y: print('  replay:', x[:150]); print('  stored:', y[:150]); break
sys.exit(0 if ok else 1)
