import numpy as np, sys
sys.argv=['x']
exec(open('code/analyze.py').read().split('rows=[]')[0])
rng=np.random.default_rng(777)
def rd(x,th):
    z=np.exp(2j*np.pi*th*x); ph=(th*x)%1.0
    c=(np.angle(z.mean())/(2*np.pi))%1.0
    cen=(((ph-c+0.5)%1.0)-0.5)  # offset from centre
    return float(((ph>1/3)&(ph<2/3)).mean()), c, float((abs(cen)<1/6).mean())
out=[]
for tag,t,a,s,seed in jobs:
    m=np.fromfile(f'out/{tag}.bin',dtype=np.uint32).astype(np.int64)
    late=m[(m>2**21)&(m<=2**22)]
    th,st=spec(late); mid,c,cs=rd(late,th)
    cm=[];cc=[];cx=[]
    for _ in range(5):
        x=rng.integers(2**21+1,2**22+1,len(late)); th2,_=spec(x); r=rd(x,th2); cm.append(r[0]);cc.append(r[1]);cx.append(r[2])
    l=f'| {tag} | {th:.5f} | {st:.3f} | {mid:.3f} | {c:.3f} | {cs:.3f} | {np.mean(cm):.3f} ({min(cm):.3f}-{max(cm):.3f}) | {np.mean(cx):.3f} |'
    print(l,flush=True); out.append(l)
open('own_cols.txt','w').write('\n'.join(out))
