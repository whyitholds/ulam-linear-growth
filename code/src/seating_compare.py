# Compare an output of the seating stages with the stored one.  usage: seating_compare.py STORED NEW
# .json: equal, floats to 1e-9 relative.  .tsv: every row of NEW (the same header) is a row of STORED, field by field (floats to 1e-9);
# NEW may hold a subset of the rows (a run with fewer K or fewer starts).  Exit 0 if equal, 1 with the first difference.
import json, sys, csv
def eq(a, b):
    if isinstance(a, dict): return isinstance(b, dict) and a.keys() == b.keys() and all(eq(a[k], b[k]) for k in a)
    if isinstance(a, list): return isinstance(b, list) and len(a) == len(b) and all(eq(x, y) for x, y in zip(a, b))
    if isinstance(a, float) and isinstance(b, float): return abs(a - b) <= 1e-9 * max(1.0, abs(a), abs(b))
    return a == b
def feq(x, y):
    if x == y: return True
    try: return abs(float(x) - float(y)) <= 1e-9 * max(1.0, abs(float(x)))
    except ValueError: return False
s, n = sys.argv[1], sys.argv[2]
if s.endswith('.json'):
    ok = eq(json.load(open(s)), json.load(open(n))); print('EQUAL' if ok else 'DIFFERENT', n); sys.exit(0 if ok else 1)
S = list(csv.reader(open(s), delimiter='\t')); N = list(csv.reader(open(n), delimiter='\t'))
if S[0] != N[0]: print('DIFFERENT header'); sys.exit(1)
rows = S[1:]
for r in N[1:]:
    if not any(len(q) == len(r) and all(feq(a, b) for a, b in zip(q, r)) for q in rows): print('NOT IN STORED', r); sys.exit(1)
print('EQUAL on', len(N) - 1, 'rows')
