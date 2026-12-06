import numpy as np, glob, re, sys
L=2000; N=1<<22
jobs=[l.split() for l in open('code/jobs.txt')]
rng=np.random.default_rng(12345)
def spec(x,theta_grid_pad=8):
    # strongest freq of x (integers in octave) over theta in [1e-3, .5]: padded FFT then local refine
    lo=x.min(); n=int(x.max()-lo+1); sz=1<<int(np.ceil(np.log2(n*theta_grid_pad)))
    ind=np.zeros(n); ind[x-lo]=1
    F=np.fft.rfft(ind,sz); fr=np.arange(len(F))/sz
    # |sum e^{2pi i th m}| with m offset lo: modulus invariant
    mag=np.abs(F); ok=(fr>=2**-18)&(fr<=0.5); idx=np.argmax(np.where(ok,mag,0))
    th=fr[idx]
    from_ = np.linspace(th-1.5/sz,th+1.5/sz,401)
    v=[abs(np.exp(2j*np.pi*t*x).sum()) for t in from_]
    k=int(np.argmax(v)); return from_[k], v[k]/len(x)
def strength(x):
    return spec(x)
rows=[]
for tag,t,a,s,seed in jobs:
    t=float(t);a=float(a);s=int(s)
    m=np.fromfile(f'out/{tag}.bin',dtype=np.uint32).astype(np.int64)
    B=m[m<=L]
    # basis = members <=L (all members<=L are basis)
    bh=np.exp(2j*np.pi*t*B).sum()/len(B)
    txt=open(f'out/{tag}.txt').read()
    octs={int(l.split()[1]):int(l.split()[2]) for l in txt.splitlines() if l.startswith('oct ')}
    d={j:octs[j]/2**j for j in range(13,22)}  # octave (2^j,2^(j+1)], complete up to j=21
    late=m[(m>2**21)&(m<=2**22)]
    th,st=strength(late)
    ctl=[strength(rng.integers(2**21+1,2**22+1,len(late)))[1] for _ in range(5)]
    ph=lambda x:(t*x)%1.0
    mid=lambda x:float(((ph(x)>1/3)&(ph(x)<2/3)).mean())
    ctr=lambda x:(np.angle(np.exp(2j*np.pi*t*x).mean())/(2*np.pi))%1.0
    dd=[d[j] for j in range(13,22)]
    ratio=dd[-1]/dd[-2]; 
    rows.append((tag,t,a,s,seed,bh,len(B),dd,th,st,np.mean(ctl),np.max(ctl),mid(late),ctr(late),mid(B),ctr(B),len(late)))
    # print
    print(tag,'B^=%.3f%+.3fi |B^|=%.3f nB=%d'%(bh.real,bh.imag,abs(bh),len(B)),'d(13..21)=',' '.join('%.5f'%x for x in dd),
      '| th=%.5f diff=%.5f str=%.3f ctl=%.3f/%.3f | mid_late=%.3f ctr=%.3f mid_B=%.3f ctrB=%.3f nlate=%d'%(th,th-t,st,np.mean(ctl),np.max(ctl),mid(late),ctr(late),mid(B),ctr(B),len(late)),flush=True)
