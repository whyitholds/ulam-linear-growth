# usage: python3 prefix_tables.py READ.jsonl   -- the stored readings as three tables (known answers and RED; the prefixes; the arm)
import json, sys, re
R=[json.loads(l) for l in open((sys.argv[1] if len(sys.argv) > 1 else 'read.jsonl'))]
TOL=3.5e-5   # the note's TAKES tolerance in recfromsets (|theta* - theta0| <= 3.5e-5)
def row(r,H):
    h=r.get(f'H{H}')
    if h is None: return None
    takes = h['line'] and r['seq_line']>0 and h['dist']<=TOL
    return h, takes
def fmt(r,H):
    x=row(r,H)
    if not x: return None
    h,t=x
    d = f"{h['dist']:.2e}" if h['dist'] is not None else '-'
    return f"| {r['name']} | 2^{H} | {h['ratio']:.3f} / {h['ratio_prev']:.3f} | {h['cls']} | {h['theta']:.6f} | {h['strength']:.3f} / {h['ctl']:.3f} | {'LINE' if h['line'] else 'no line'} | {d} | {'TAKES' if t else '-'} |"
hdr="| run | height | ratio last / previous doubling | fate | strongest theta | strength / 3x-control basis (largest of 5 shuffles) | line | dist to sequence line | takes |\n|---|---|---|---|---|---|---|---|---|"
out=[]
for title,pat in (('known answers and RED',r'^(known|RED)'),('U(1,2), U(1,3), U(2,3) prefixes',r'^U'),('arm: random K-sets in the span',r'^arm')):
    out.append(f'\n### {title}\n'+hdr)
    for r in R:
        if re.match(pat,r['name']):
            for H in (22,24):
                s=fmt(r,H)
                if s and not (re.match(r'^arm',r['name']) and False): out.append(s)
print('\n'.join(out))
