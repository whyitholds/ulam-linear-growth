import json, numpy as np, os, collections
R=[]
for L in (500,2000,8000):
    for f in (f'res_L{L}.jsonl',f'res_a0_L{L}.jsonl'):
        if os.path.exists(f): R+= [json.loads(l) for l in open(f)]
seen={}
for r in R: seen[r['tag']]=r
R=sorted(seen.values(),key=lambda r:(r['L'],r['theta0'],r['a'],r['seed']))
def kind(r):
    strong=r['strength']>3*r['ctlmax']
    if r['locked'] and strong: return 'LOCK@θ₀'
    if strong and abs(r['diff'])<=3e-4: return 'near θ₀'
    if strong: return 'strong elsewhere'
    return 'none'
for r in R: r['kind']=kind(r)
lines=['| L | θ₀ | a | seed | B̂(θ₀)/|B| Re (mod) | density last two octaves | class | θ* (diff) | strength | ctl mean/max | lock | share ±1/6 of centre at θ*; centre |','|-|-|-|-|-|-|-|-|-|-|-|-|']
for r in R:
    lines.append(f"| {r['L']} | {r['theta0']} | {r['a']:.2f} | {r['seed']} | {r['bre']:+.3f} ({r['bmod']:.3f}) | {r['dl2']:.5f}, {r['dl1']:.5f} (x{r['ratio']:.2f}) | {r['cls']} | {r['th']:.6f} ({r['diff']:+.1e}) | {r['strength']:.3f} | {r['ctlmean']:.3f}/{r['ctlmax']:.3f} | {r['kind']} | {r['share']:.3f}; {r['centre']:.3f} |")
lines.append('')
lines.append('TABLE BY (L, a), 6 worlds each (2 θ₀ × 3 seeds; a = 0: 3 reference worlds, not in the design). strict LOCK = strongest freq within 1e-5 of θ₀ AND strength > 3× control max; near = within 3e-4 and strength > 3×control max; elsewhere = strong peak not at θ₀.')
lines.append('| L | a | n | LOCK@θ₀ (strict) | near θ₀ | strong elsewhere | none | FLAT | CURVE | DEC off-curve | CURVE-class but LOCK@θ₀ | median plateau density (FLAT, last octave) | mean B̂ Re | range B̂ Re |')
lines.append('|-|-|-|-|-|-|-|-|-|-|-|-|-|-|')
for L in (500,2000,8000):
    for a in sorted(set(r['a'] for r in R if r['L']==L)):
        w=[r for r in R if r['L']==L and r['a']==a]; c=collections.Counter(r['kind'] for r in w); k=collections.Counter(r['cls'] for r in w)
        fl=[r['dl1'] for r in w if r['cls']=='FLAT']; b=[r['bre'] for r in w]
        lines.append(f"| {L} | {a:.2f} | {len(w)} | {c['LOCK@θ₀']} | {c['near θ₀']} | {c['strong elsewhere']} | {c['none']} | {k['FLAT']} | {k['CURVE']} | {k['OTHER']} | {sum(1 for r in w if r['cls']=='CURVE' and r['kind']=='LOCK@θ₀')} | {np.median(fl) if fl else float('nan'):.5f} | {np.mean(b):+.3f} | {min(b):+.3f}..{max(b):+.3f} |")
lines.append('')
lines.append('SEPARATION of FLAT vs not-FLAT per L (AUC = P(a random FLAT world has larger score than a random non-FLAT one); 0.5 = none):')
for L in (500,2000,8000):
    w=[r for r in R if r['L']==L and r['a']>0]; F=[r for r in w if r['cls']=='FLAT']; N=[r for r in w if r['cls']!='FLAT']
    if not F or not N: lines.append(f'- L={L}: FLAT {len(F)}, not-FLAT {len(N)} — no AUC'); continue
    def auc(f): return np.mean([ (1.0 if f(x)>f(y) else 0.5 if f(x)==f(y) else 0.0) for x in F for y in N])
    def auc2(f,P,Q): return np.mean([ (1.0 if f(x)>f(y) else 0.5 if f(x)==f(y) else 0.0) for x in P for y in Q])
    Lk=[r for r in w if r['kind']=='LOCK@θ₀']; NL=[r for r in w if r['kind']!='LOCK@θ₀']
    lines.append(f"- L={L}: strict LOCK@θ₀ {len(Lk)} vs not {len(NL)}: AUC by a = {auc2(lambda r:r['a'],Lk,NL) if Lk and NL else float('nan'):.3f}; by -B̂ Re = {auc2(lambda r:-r['bre'],Lk,NL) if Lk and NL else float('nan'):.3f}; -B̂ Re of not-FLAT max {max(-r['bre'] for r in N):.3f}, of FLAT min {min(-r['bre'] for r in F):.3f}; a of not-FLAT max {max(r['a'] for r in N):.2f}, of FLAT min {min(r['a'] for r in F):.2f}")
    lines.append(f"- L={L}: FLAT {len(F)}, not-FLAT {len(N)}; AUC by a = {auc(lambda r:r['a']):.3f}; by -B̂ Re = {auc(lambda r:-r['bre']):.3f}")
open('tables.md','w').write('\n'.join(lines)); print('\n'.join(lines[len(R)+2:]))
