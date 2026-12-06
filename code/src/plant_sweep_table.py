import json,numpy as np
R=[json.loads(l) for l in open('out/res.jsonl')]
th0=sorted(set(r['theta0'] for r in R))
L=['| θ0 | sign | locked k/3 | pos. density k/3 | class (b1,b2,b3) | θ* (b1,b2,b3) | strength / ctl max (b1,b2,b3) | centre (b1,b2,b3) | share ±1/6 | Re B̂/\\|B\\| (b1,b2,b3) | periodic (b1,b2,b3) |','|-|-|-|-|-|-|-|-|-|-|-|']
for t in th0:
  for s in (1,-1):
    w=sorted([r for r in R if r['theta0']==t and r['s']==s],key=lambda r:r['seed'])
    f=lambda k,fm:','.join(fm%r[k] for r in w)
    L.append(f"| {t} | {'AT(+)' if s==1 else 'OPP(−)'} | {sum(r['locked'] for r in w)} | {sum(r['cls']=='FLAT' for r in w)} | {','.join(r['cls'] for r in w)} | {f('th','%.5f')} | {','.join('%.2f/%.3f'%(r['strength'],r['ctlmax']) for r in w)} | {f('centre','%.2f')} | {f('share','%.2f')} | {f('bre','%+.3f')} | {','.join(str(r['period']) if r['period'] else 'no' for r in w)} |")
open('out/table.md','w').write('\n'.join(L)); print('\n'.join(L))
