# reads the sequences (members of (2^21,2^22]) and the recursions' p(n) on the same window with ONE reader:
# strongest theta in [8/W, 1/2] of |sum w_n e^{2 pi i theta n}| / sum w_n on the grid 1/(4W) (grow_fourier.py's reader, weights 1 for a sequence);
# five controls: a sequence -> the same count drawn uniformly from the window; a recursion -> its weights shuffled over the window.
import sys, json, numpy as np
J='./work'
lo,hi=1<<21,1<<22; W=hi-lo
U={20:1.96e-3,21:1.41e-3}   # the decreasing curve at L=2000 as plant_sweep_an.py has it
def top(x):  # x: weights on (lo,hi], index n-lo-1
    F=np.abs(np.fft.rfft(x,4*W)); th=np.arange(len(F))/(4*W); ok=(th>=8.0/W)&(th<=0.5)
    k=int(np.argmax(np.where(ok,F,0))); return float(th[k]),float(F[k]/x.sum())
def cls(d20,d21):
    return 'CURVE' if all(abs(d/u-1)<=0.10 for d,u in ((d20,U[20]),(d21,U[21]))) else ('FLAT' if d21/d20>0.9 else 'OTHER')
def octs(f): return {int(l.split()[1]):float(l.split()[2]) for l in open(f) if l.startswith('oct ')}
rng=np.random.default_rng(20261204)
out=[]
for l in open(J+'/jobs.txt'):
    tag,t,a,s,seed=l.split(); t=float(t); a=float(a); s=int(s)
    so=octs(f'{J}/seq/{tag}.txt'); ro=octs(f'{J}/rec/{tag}.txt')
    m=np.fromfile(f'{J}/seq/{tag}.bin',dtype=np.uint32).astype(np.int64); late=m[(m>lo)&(m<=hi)]
    x=np.zeros(W); x[late-lo-1]=1; ths,sts=top(x); cs=[top(np.bincount(rng.choice(W,size=len(late),replace=False),minlength=W).astype(float))[1] for _ in range(5)]
    p=np.fromfile(f'{J}/rec/{tag}.p',dtype=np.float64); assert len(p)==W
    thr,str_=top(p); cr=[top(rng.permutation(p))[1] for _ in range(5)]
    sd=[so[j]/2**j for j in (20,21)]; rd=[ro[j]/2**j for j in (20,21)]
    out.append(dict(tag=tag,t0=t,a=a,s=s,seed=int(seed),seq_cls=cls(*sd),seq_d20=sd[0],seq_d21=sd[1],seq_th=ths,seq_str=sts,seq_ctl=max(cs),
      rec_cls=cls(*rd),rec_d20=rd[0],rec_d21=rd[1],rec_th=thr,rec_str=str_,rec_ctl=max(cr),rec_sum_window=float(p.sum()),seq_count=len(late)))
    print(tag,out[-1]['seq_cls'],out[-1]['rec_cls'],'%.6f %.3f | %.6f %.3f'%(ths,sts,thr,str_),flush=True)
json.dump(out,open(J+'/sets_read.json','w'),indent=1)
