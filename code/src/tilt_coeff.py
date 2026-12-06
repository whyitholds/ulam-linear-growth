# tilt_coeff.py -- the Fourier coefficient of the initial set (divided by its size) at the frequency each tilted sequence takes, for the 84 sets of
# data/plant/sweep and data/plant/noteplant. usage: python3 -B tilt_coeff.py OUT.tsv   (reads $DR/plant/, default data/plant/)
# Gate (assert): the coefficient at theta0 of the regenerated initial set equals the stored bre/bmod.
import json, math, re, cmath, sys, os
D=os.environ.get('DR','data')+'/plant/'
M=(1<<64)-1
def basis(L,p,seed,t,a,s):
    st=seed; B=[]
    for b in range(1,L+1):
        st=(st+0x9E3779B97F4A7C15)&M; z=st
        z=((z^(z>>30))*0xBF58476D1CE4E5B9)&M; z=((z^(z>>27))*0x94D049BB133111EB)&M; z^=z>>31
        u=(z>>11)*(1.0/9007199254740992.0)
        q=p*(1+s*a*math.cos(2*math.pi*t*b))
        if q>=1.0 or u<q: B.append(b)
    return B
def coef(B,f): return sum(cmath.exp(2j*math.pi*f*n) for n in B)/len(B)
U={20:1.96e-3,21:1.41e-3}
rows=[]; gate=[]
# sweep
res={json.loads(l)['tag']:json.loads(l) for l in open(D+'sweep/res.jsonl')}
for l in open(D+'sweep/jobs.txt'):
    tag,t,a,s,seed=l.split(); t=float(t);a=float(a);s=int(s);seed=int(seed)
    r=res[tag]; B=basis(2000,0.5,seed,t,a,s); c0=coef(B,t)
    gate.append((tag,c0.real-r['bre'],abs(c0)-r['bmod']))
    rows.append(dict(src='sweep',tag=tag,t0=t,s=s,cls=r['cls'],th=r['th'],B=B))
# noteplant
an={l.split()[0]:l for l in open(D+'noteplant/analysis.txt')}
for l in open(D+'noteplant/jobs.txt'):
    tag,t,a,s,seed=l.split(); t=float(t);a=float(a);s=int(s);seed=int(seed)
    if a==0: continue
    txt=open(D+f'noteplant/{tag}.txt').read().splitlines()
    octs={int(q.split()[1]):int(q.split()[2]) for q in txt if q.startswith('oct ')}
    d={j:octs[j]/2**j for j in (20,21)}
    cls='CURVE' if all(abs(d[j]/U[j]-1)<=0.10 for j in (20,21)) else ('FLAT' if d[21]/d[20]>0.9 else 'OTHER')
    m=re.search(r'B\^=([-+0-9.]+)([-+][0-9.]+)i',an[tag]); bre=float(m.group(1))
    th=float(re.search(r'th=([0-9.]+)',an[tag]).group(1))
    B=basis(2000,0.5,seed,t,a,s); c0=coef(B,t)
    gate.append((tag,c0.real-bre,None))
    rows.append(dict(src='noteplant',tag=tag,t0=t,s=s,cls=cls,th=th,B=B))
print('sets',len(rows),'sweep',sum(r['src']=='sweep' for r in rows))
print('gate max |dre|',max(abs(g[1]) for g in gate if g[0] in res),'max|dmod|',max(abs(g[2]) for g in gate if g[2] is not None),'noteplant max |dre| (3-digit stored)',max(abs(g[1]) for g in gate if g[0] not in res))
gmax=max(abs(g[1]) for g in gate if g[0] in res); gmod=max(abs(g[2]) for g in gate if g[2] is not None); gnp=max(abs(g[1]) for g in gate if g[0] not in res)
assert gmax<1e-9 and gmod<1e-9 and gnp<6e-4, ('gate: coefficient at theta0 differs from the stored bre/bmod',gmax,gmod,gnp)
out=open(sys.argv[1],'w'); out.write('src\ttag\ttheta0\tsign\tcls\tf_taken\tRe\tIm\tabs\tsignRe\t(f-theta0)*L\twithin1/L\n')
ex=[];cnt={}
for r in rows:
    c=coef(r['B'],r['th']); dd=(r['th']-r['t0'])*2000; near=abs(dd)<=1
    out.write(f"{r['src']}\t{r['tag']}\t{r['t0']}\t{r['s']}\t{r['cls']}\t{r['th']:.8f}\t{c.real:.4f}\t{c.imag:.4f}\t{abs(c):.4f}\t{'-' if c.real<0 else '+'}\t{dd:.3f}\t{near}\n")
    if r['tag']=='t0.05_a0.6_s1_b2': print('KNOWN',c)
    if r['cls']=='FLAT':
        k=(r['src'],'near' if near else 'elsewhere','neg' if c.real<0 else 'nonneg'); cnt[k]=cnt.get(k,0)+1
        if c.real>=0: ex.append((r['tag'],r['cls'],round(r['th'],6),round(c.real,4),round(dd,2),near))
for k in sorted(cnt): print(k,cnt[k])
print('EXC',ex)
from collections import Counter
print(Counter((r['src'],r['cls']) for r in rows))
