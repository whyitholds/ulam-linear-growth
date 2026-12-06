# reads the dumped recursions p(n) on (2^22,2^24] with the recfromsets reader (strongest theta in [8/W,1/2] of |sum p(n) e^{2 pi i theta n}|/sum p(n), grid 1/(4W); controls = p shuffled over the window, 5 draws),
# on both doublings (2^22,2^23] and (2^23,2^24]; and the stored sequence's level/line from data/growth_a2 (stored outputs).
import re, json, numpy as np
D='data'
J='.'
def octs(f): return {int(l.split()[1]):float(l.split()[2]) for l in open(f) if l.startswith('oct ')}
cur={j:v/2**j for j,v in octs(D+'/closure/out26.txt').items()}
for j in range(25,32): cur[j]=cur[j-1]*0.72
def cls(d,j):
    if d[j]<=0 or d[j-1]<=0 or d[j]<1e-6: return 'DIES'
    if all(abs(d[i]/cur[i]-1)<=0.10 for i in (j-1,j)): return 'CURVE'
    return 'FLAT' if d[j]/d[j-1]>0.9 else 'OTHER'
def top(x,lo=None):
    W=len(x); F=np.abs(np.fft.rfft(x,4*W)); th=np.arange(len(F))/(4*W); ok=(th>=8.0/W)&(th<=0.5)
    G=np.where(ok,F,0); k=int(np.argmax(G)); s=x.sum()
    # the three strongest separate peaks (local maxima, >= 50 grid steps apart) for the table of lines
    idx=np.argsort(-G)[:2000]; pk=[]
    for i in idx:
        if all(abs(int(i)-q)>200 for q,_ in pk): pk.append((int(i),float(F[i]/s)))
        if len(pk)==3: break
    return float(th[k]),float(F[k]/s),[(float(th[i]),v) for i,v in pk]
rng=np.random.default_rng(20261204)
jobs=[l.split() for l in open(J+'/src/jobs.txt')]
out=[]
for n,b,seed in jobs:
    mo=octs(f'{J}/work/{n}.txt'); st=octs(f'{D}/growth_a2/model_{n}.txt'); so=octs(f'{D}/growth_a2/{n}.txt')
    eq=all(mo[j]==st[j] for j in st)          # ce=25 run's octave sums equal the stored ce=24 run's on every stored doubling
    dm={j:mo[j]/2**j for j in mo}; ds={j:so[j]/2**j for j in so}
    m=re.search(r'top line ([\d.]+) at theta ([\d.]+)',open(f'{D}/growth_a2/{n}.txt').read()); sl=(float(m.group(1)),float(m.group(2)))
    p=np.fromfile(f'{J}/work/{n}.p',dtype=np.float64); assert len(p)==3*2**22
    r=dict(name=n,basis=b,stored_oct_equal=eq,seq_top_j=max(so),seq_line=sl,sums={j:float(mo[j]) for j in (21,22,23)})
    for j in (22,23):
        x=p[(2**j-2**22):(2**(j+1)-2**22)]; assert abs(x.sum()-mo[j])<1e-3*mo[j], (x.sum(),mo[j])
        th,sg,pk=top(x); ctl=max(top(rng.permutation(x))[1] for _ in range(5))
        r[f'w{j}']=dict(rec_cls=cls(dm,j),rec_d=dm[j],rec_ratio=dm[j]/dm[j-1],seq_cls=cls(ds,j) if j in ds and j-1 in ds else None,seq_d=ds.get(j),seq_ratio=(ds[j]/ds[j-1]) if j in ds else None,
                        th=th,strength=sg,ctl=ctl,peaks=pk)
    r['seq_cls_own_top']=cls(ds,max(so)); r['seq_d_own_top']=ds[max(so)]; r['seq_ratio_own_top']=ds[max(so)]/ds[max(so)-1]
    out.append(r); print(n,eq,json.dumps(r,default=float)[:1500],flush=True)
json.dump(out,open(J+'/rec_read.json','w'),indent=1,default=float)
