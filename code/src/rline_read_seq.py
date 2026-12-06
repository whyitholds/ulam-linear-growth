# same-window, same-reader comparison: the REGENERATED sequence (grow2, stored program, same seed) vs the recursion's p(n), strongest theta in [8/W,1/2] on grid 1/(4W)
import sys, numpy as np, json
J='.'
def top(x):
    W=len(x); F=np.abs(np.fft.rfft(x,4*W)); th=np.arange(len(F))/(4*W); ok=(th>=8.0/W)&(th<=0.5); G=np.where(ok,F,0); k=int(np.argmax(G)); s=x.sum()
    idx=np.argsort(-G)[:3000]; pk=[]
    for i in idx:
        if all(abs(int(i)-q)>200 for q,_ in pk): pk.append((int(i),float(F[i]/s)))
        if len(pk)==3: break
    return float(th[k]),float(F[k]/s),[(float(th[i]),v) for i,v in pk]
n,jw=sys.argv[1],int(sys.argv[2])          # window (2^jw, 2^(jw+1)]
lo=2**jw; W=lo
m=np.fromfile(f'{J}/work/seq/{n}.bin',dtype=np.uint32).astype(np.int64); m=m[(m>lo)&(m<=2*lo)]
x=np.zeros(W); x[m-lo-1]=1
rng=np.random.default_rng(7); ctl=max(top(np.bincount(rng.choice(W,size=len(m),replace=False),minlength=W).astype(float))[1] for _ in range(5))
th,sg,pk=top(x)
if jw>=22 and jw<=23 and n!='s1_p03b2': p=np.fromfile(f'{J}/work/{n}.p',dtype=np.float64); y=p[lo-2**22:2*lo-2**22]
else: p=np.fromfile(f'{J}/work/{n}.p21',dtype=np.float64); y=p
rth,rsg,rpk=top(y)
print(json.dumps(dict(name=n,window=jw,count=len(m),seq_th=th,seq_str=sg,seq_ctl=ctl,seq_peaks=pk,rec_th=rth,rec_str=rsg,rec_peaks=rpk,rec_level=float(y.sum()/W),seq_level=len(m)/W,dtheta=th-rth,rel=(th-rth)/th)))
