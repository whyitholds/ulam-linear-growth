def oc(f): return {int(l.split()[1]): float(l.split()[2]) for l in open(f) if l.startswith('oct ')}
D='data/growth_a2/'
for s in (1,2):
  for k in ('p06b1','p06b2','p09b1','p09b2'):
    for kind,f,jmax in (('SEQ ',f's{s}_{k}.txt',99),('REC ',f'model_s{s}_{k}.txt',22)):
        o=oc(D+f); js=[j for j in sorted(o) if 12<=j<=jmax and o[j]>0]; d={j:o[j]/2**j for j in js}
        print(f's{s} {k} {kind} top j {js[-1]} d %.3g'%d[js[-1]],'ratios',' '.join('%.3f'%(d[j]/d[j-1]) for j in js[-5:]))
