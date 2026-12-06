# dose_an.py L  -> reads out/L{L}_*.bin/.txt, writes res{os.environ.get('SUF','')}_L{L}.jsonl (one line per world)
import numpy as np, sys, json, os, scipy.fft as sf
L=int(sys.argv[1]); only=None
shard=(int(sys.argv[2]),int(sys.argv[3])) if len(sys.argv)>3 else (0,1)
import os
done=set(json.loads(l)['tag'] for l in open(f'res{os.environ.get('SUF','')}_L{L}.jsonl')) if os.path.exists(f'res{os.environ.get('SUF','')}_L{L}.jsonl') else set()
jobs=[l.split() for l in open(os.environ.get('JOBS','code/jobs.txt')) if l.split()[1]==str(L)]
U={20:1.96e-3,21:1.41e-3,22:1.020e-3,23:7.38e-4,24:5.28e-4}   # the decreasing curve of Section 3, density on (2^j,2^(j+1)]
rng=np.random.default_rng(4242)
def spec(x,pad):
    lo=int(x.min()); n=int(x.max()-lo+1); sz=1<<int(np.ceil(np.log2(n*pad)))
    ind=np.zeros(n,dtype=np.float32); ind[x-lo]=1
    mag=np.abs(sf.rfft(ind,sz,workers=1)); del ind
    fr=np.arange(len(mag))/sz; mag[fr<2**-18]=0; mag[fr>0.5]=0
    th=fr[int(np.argmax(mag))]; del mag
    g=np.linspace(th-1.5/sz,th+1.5/sz,401); v=np.empty(401)
    for i,t in enumerate(g): v[i]=abs(np.exp(2j*np.pi*((t*x)%1.0)).sum())
    k=int(np.argmax(v)); return float(g[k]), float(v[k]/len(x))
def rd(x,th):
    ph=(th*x)%1.0; c=(np.angle(np.exp(2j*np.pi*ph).mean())/(2*np.pi))%1.0
    off=((ph-c+0.5)%1.0)-0.5
    return c,float((abs(off)<1/6).mean())
out=open(f'res{os.environ.get('SUF','')}_L{L}.jsonl','a')
for ji,(tag,_,t,a,seed,ce) in enumerate(jobs):
    if ji%shard[1]!=shard[0] or tag in done: continue
    t=float(t);a=float(a);ce=int(ce);cap=1<<ce
    m=np.fromfile(f'out/{tag}.bin',dtype=np.uint32).astype(np.int64)
    txt=open(f'out/{tag}.txt').read().splitlines()
    assert any(l.startswith('anatomy') for l in txt) and not any(l.startswith('partial_upto') for l in txt),tag
    octs={int(l.split()[1]):int(l.split()[2]) for l in txt if l.startswith('oct ')}
    j0=int(np.ceil(np.log2(L)))+1
    d={j:octs[j]/2**j for j in range(j0,ce)}
    dl2,dl1=d[ce-2],d[ce-1]; ratio=dl1/dl2
    oncurve=all(abs(d[j]/U[j]-1)<=0.10 for j in (ce-2,ce-1))
    cls='CURVE' if oncurve else ('FLAT' if ratio>0.9 else f'OTHER')
    B=m[m<=L]; bh=np.exp(2j*np.pi*t*B).sum()/len(B)
    late=m[(m>cap//2)&(m<=cap)]
    pad=8 if ce<=22 else 4
    th,st=spec(late,pad)
    ctl=[spec(rng.integers(cap//2+1,cap+1,len(late)),pad)[1] for _ in range(5)]
    c,cs=rd(late,th)
    r=dict(tag=tag,L=L,theta0=t,a=a,seed=int(seed),nB=len(B),bre=bh.real,bmod=abs(bh),dens=d,dl2=dl2,dl1=dl1,ratio=ratio,cls=cls,
           th=th,diff=th-t,strength=st,ctlmean=float(np.mean(ctl)),ctlmax=float(np.max(ctl)),locked=bool(abs(th-t)<=1e-5),
           centre=c,share=cs,nlate=len(late))
    out.write(json.dumps(r)+'\n'); out.flush(); print(tag,cls,'%.5f %.5f'%(dl2,dl1),'th %.6f diff %.1e str %.3f ctl %.3f/%.3f'%(th,th-t,st,np.mean(ctl),np.max(ctl)),flush=True)
