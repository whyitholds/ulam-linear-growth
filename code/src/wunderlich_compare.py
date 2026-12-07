# Compare readings of wunderlich_reader.py with the stored ones, matched by (tag, N, M, form); floats to 1e-9 relative.
# usage: wunderlich_compare.py STORED NEW [MAXN]   (readings of NEW above N = MAXN are not compared)   exit 0 if equal
import json, sys
def eq(a, b):
    if isinstance(a, dict): return isinstance(b, dict) and a.keys() == b.keys() and all(eq(a[k], b[k]) for k in a)
    if isinstance(a, list): return isinstance(b, list) and len(a) == len(b) and all(eq(x, y) for x, y in zip(a, b))
    if isinstance(a, float) and isinstance(b, float): return (a != a and b != b) or abs(a - b) <= 1e-9 * max(1.0, abs(a), abs(b))
    return a == b
key = lambda r: (r['tag'], r['N'], r['M'], r['form'])
st = {key(r): r for r in map(json.loads, open(sys.argv[1]))}; n = 0
for r in map(json.loads, open(sys.argv[2])):
    s = st.get(key(r))
    if s is None or not eq(s, r): print('DIFFERENT', key(r), '| theta', r['theta_ref'], 'stored', None if s is None else s['theta_ref']); sys.exit(1)
    n += 1
print('EQUAL on', n, 'readings')
