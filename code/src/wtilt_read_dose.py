# usage: read_dose.py L  -> reads work/seq, work/rec for the sets of work/jobs_L{L}.txt (tag L theta a seed ce), writes work/read_L{L}.json
# same reader as recfromsets_2026-12-04/src/read_sets.py (strongest theta in [8/W,1/2] of |sum w e^{2 pi i theta n}|/sum w on grid 1/(4W); w = indicator / p(n)),
# window (2^(ce-1), 2^ce]; controls: 5 uniform draws of the same count (sequence) / 5 shuffles of the weights (recursion).
# beside it the stored dose-table row of the SAME sequence (data/plant/dose/res_L{L}.jsonl: cls, refined th, strength, locked at 1e-5).
import sys, json, numpy as np
L=int(sys.argv[1]); J='./work'
STO='data/plant/dose/res_L%d.jsonl'%L
sto={json.loads(l)['tag']:json.loads(l) for l in open(STO)}
U={20:1.96e-3,21:1.41e-3,22:1.020e-3,23:7.38e-4,24:5.28e-4}   # plant_dose_an.py's curve
def top(x,W):
    F=np.abs(np.fft.rfft(x,4*W)); th=np.arange(len(F))/(4*W); ok=(th>=8.0/W)&(th<=0.5)
    k=int(np.argmax(np.where(ok,F,0))); return float(th[k]),float(F[k]/x.sum())
def cls(d1,d2,j1,j2):
    return 'CURVE' if all(abs(d/U[j]-1)<=0.10 for d,j in ((d1,j1),(d2,j2))) else ('FLAT' if d2/d1>0.9 else 'OTHER')
def octs(f): return {int(l.split()[1]):float(l.split()[2]) for l in open(f) if l.startswith('oct ')}
rng=np.random.default_rng(20261204+L); out=[]
for l in open(f'{J}/jobs_L{L}.txt'):
    tag,_,t,a,seed,ce=l.split(); t=float(t); a=float(a); ce=int(ce); lo,hi=1<<(ce-1),1<<ce; W=lo
    try: so=octs(f'{J}/seq/{tag}.txt'); ro=octs(f'{J}/rec/{tag}.txt'); p=np.fromfile(f'{J}/rec/{tag}.p',dtype=np.float64)
    except FileNotFoundError: continue
    assert len(p)==W
    m=np.fromfile(f'{J}/seq/{tag}.bin',dtype=np.uint32).astype(np.int64); late=m[(m>lo)&(m<=hi)]
    x=np.zeros(W); x[late-lo-1]=1; ths,sts=top(x,W); cs=[top(np.bincount(rng.choice(W,size=len(late),replace=False),minlength=W).astype(float),W)[1] for _ in range(5)]
    thr,strr=top(p,W); cr=[top(rng.permutation(p),W)[1] for _ in range(5)]
    j1,j2=ce-2,ce-1; sd=[so[j]/2**j for j in (j1,j2)]; rd=[ro[j]/2**j for j in (j1,j2)]
    s=sto[tag]
    out.append(dict(tag=tag,L=L,t0=t,a=a,seed=int(seed),ce=ce,
      stored_cls=s['cls'],stored_th=s['th'],stored_str=s['strength'],stored_ctl=s['ctlmax'],stored_locked=s['locked'],stored_ratio=s['ratio'],stored_d2=s['dl1'],
      seq_cls=cls(*sd,j1,j2),seq_d1=sd[0],seq_d2=sd[1],seq_th=ths,seq_str=sts,seq_ctl=max(cs),
      rec_cls=cls(*rd,j1,j2),rec_d1=rd[0],rec_d2=rd[1],rec_th=thr,rec_str=strr,rec_ctl=max(cr)))
    print(tag,out[-1]['stored_cls'],out[-1]['seq_cls'],out[-1]['rec_cls'],'%.6f %.3f | %.6f %.3f'%(ths,sts,thr,strr),flush=True)
json.dump(out,open(f'{J}/read_L{L}.json','w'),indent=1)
