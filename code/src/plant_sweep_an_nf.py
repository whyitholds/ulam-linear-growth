import numpy as np, json, scipy.fft as sf
L=2000; cap=1<<22
U={20:1.96e-3,21:1.41e-3}
rng=np.random.default_rng(4242)
def spec(x,pad=8):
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
def period(m):
    # exact eventual-period test on the last octave (2^21,2^22]: smallest P<=65536 with x[n]=x[n+P] for all n in the window
    W=1<<21; x=np.zeros(W); x[m[m>W]-W-1]=1
    sz=1<<23; F=sf.rfft(x,sz); ac=np.rint(sf.irfft(F*np.conj(F),sz)[:65537]).astype(np.int64)
    cs=np.concatenate([[0],np.cumsum(x).astype(np.int64)]); tot=cs[-1]
    for P in range(1,65537):
        if ac[P]==cs[W-P]==tot-cs[P]: return P
    return 0
out=open('out/res.jsonl','w')
for l in open('code/jobs.txt'):
    tag,t,a,s,seed=l.split(); t=float(t); s=int(s)
    m=np.fromfile(f'out/scratch/{tag}.bin',dtype=np.uint32).astype(np.int64)
    txt=open(f'out/{tag}.txt').read().splitlines()
    assert any(q.startswith('anatomy') for q in txt) and not any(q.startswith('partial') for q in txt),tag
    octs={int(q.split()[1]):int(q.split()[2]) for q in txt if q.startswith('oct ')}
    d={j:octs[j]/2**j for j in range(12,22)}
    dl2,dl1=d[20],d[21]; ratio=dl1/dl2
    cls='CURVE' if all(abs(d[j]/U[j]-1)<=0.10 for j in (20,21)) else ('FLAT' if ratio>0.9 else 'OTHER')
    B=m[m<=L]; bh=np.exp(2j*np.pi*t*B).sum()/len(B)
    late=m[(m>cap//2)&(m<=cap)]
    th,st=spec(late); ctl=[spec(rng.integers(cap//2+1,cap+1,len(late)))[1] for _ in range(5)]
    c,cs=rd(late,th); cm=max(ctl)
    locked=abs(th-t)<=1e-5 and st>3*cm
    r=dict(tag=tag,theta0=t,s=s,seed=int(seed),bre=bh.real,bmod=abs(bh),dl2=dl2,dl1=dl1,ratio=ratio,cls=cls,th=th,diff=th-t,
      strength=st,ctlmean=float(np.mean(ctl)),ctlmax=cm,locked=bool(locked),strong=bool(st>3*cm),centre=c,share=cs,period=period(m))
    out.write(json.dumps(r)+'\n'); out.flush(); print(tag,cls,th,st,cm,locked,r['period'],flush=True)
