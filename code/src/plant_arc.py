import numpy as np, sys, os
os.chdir(os.path.dirname(os.path.abspath(__file__))+'/..')
jobs=[l.split() for l in open('code/jobs12.txt')]
own={}
for l in open('../noteplant_repro/own_cols.txt'):
    p=[x.strip() for x in l.strip().strip('|').split('|')]
    own[p[0]]=float(p[1])
def spec(x,pad=8):  # same reader as noteplant_repro/code/analyze.py
    lo=x.min(); n=int(x.max()-lo+1); sz=1<<int(np.ceil(np.log2(n*pad)))
    ind=np.zeros(n); ind[x-lo]=1
    F=np.fft.rfft(ind,sz); fr=np.arange(len(F))/sz
    mag=np.abs(F); ok=(fr>=1e-3)&(fr<=0.5); idx=np.argmax(np.where(ok,mag,0))
    th=fr[idx]
    g=np.linspace(th-1.5/sz,th+1.5/sz,401)
    v=[abs(np.exp(2j*np.pi*t*x).sum()) for t in g]
    k=int(np.argmax(v)); return g[k], v[k]/len(x)
def refine(x,th,h):  # golden-section on |sum| to 1e-13 (phase error at m~4e6 below 1e-6 turn)
    f=lambda t:-abs(np.exp(2j*np.pi*t*x).sum())
    a,b=th-h,th+h; gr=(5**.5-1)/2
    c=b-gr*(b-a); d=a+gr*(b-a); fc,fd=f(c),f(d)
    while b-a>1e-13:
        if fc<fd: b,d,fd=d,c,fc; c=b-gr*(b-a); fc=f(c)
        else: a,c,fc=c,d,fd; d=a+gr*(b-a); fd=f(d)
    return (a+b)/2
def arc(x,th):
    ph=(th*x.astype(np.float64))%1.0
    z=np.exp(2j*np.pi*th*x.astype(np.float64)).mean()
    c=(np.angle(z)/(2*np.pi))%1.0
    d=((ph-c+0.5)%1.0)-0.5
    q=np.quantile(d,[0.005,0.995])
    return dict(c=c,nc=min(c,1-c),lo=q[0],hi=q[1],mn=d.min(),mx=d.max(),w99=q[1]-q[0],ws=d.max()-d.min(),
                outlo=float((d<q[0]).mean()),outhi=float((d>q[1]).mean()),d=d,n=len(x),R=abs(z))
R={}
for tag,t,a,s,seed in jobs:
    m=np.fromfile(f'out/{tag}.bin',dtype=np.uint32).astype(np.int64)
    late=m[(m>2**21)&(m<=2**22)]; prev=m[(m>2**20)&(m<=2**21)]
    th0,st=spec(late); th=refine(late,th0,2e-9)
    A=arc(late,th); B=arc(prev,th)
    # extra: late terms outside the previous octave's [q0.5,q99.5] arc about its own centre cB (same th)
    dl=A['d']; 
    R[tag]=dict(t=float(t),a=float(a),seed=seed,th=th,th0=th0,own=own[tag],st=st,A=A,B=B)
    print(tag,'th_reader=%.7f th_refined=%.10f own=%.5f n=%d prev=%d'%(th0,th,own[tag],len(late),len(prev)),flush=True)
def row(tag,X):
    r=R[tag]; return '| %s | %s | %s | %s | %.8f | %.4f | %.4f | %+.4f | %+.4f | %+.4f | %+.4f | %.4f | %.4f | %.4f | %.4f |'%(
        r['t'],r['a'],r['seed'],'',0,0,0,0,0,0,0,0,0,0,0)
hdr='| θ₀ | a | seed | θ* (refined) | θ* own_cols / 8× reader | c (turns) | ‖c‖ | low end q0.5% | high end q99.5% | strict min | strict max | w 99% | w strict | outside 99% low | outside 99% high |\n|-|-|-|-|-|-|-|-|-|-|-|-|-|-|-|'
def line(tag,k):
    r=R[tag]; X=r[k]
    return '| %s | %s | %d | %.9f | %.5f / %.5f | %.4f | %.4f | %+.4f | %+.4f | %+.4f | %+.4f | %.4f | %.4f | %.4f | %.4f |'%(
      r['t'],r['a'],int(r['seed'])-700,r['th'],r['own'],r['th0'],X['c'],X['nc'],X['lo'],X['hi'],X['mn'],X['mx'],X['w99'],X['ws'],X['outlo'],X['outhi'])
out=['# The arc\'s ends in the twelve locked worlds (s = −1), to 2^22; phases in TURNS of the circle at the world\'s own θ*, taken about the centre c; script code/arc.py','',
 'Seeds 1–3 = 701–703 (shared with noteplant_repro). Ends = quantiles 0.5 % / 99.5 % and strict min / max of the phases about c (in (−½,½]); w = high − low; ‖c‖ = distance of c from the nearest integer; outside share = fraction of terms below the 0.5 % quantile / above the 99.5 % quantile. θ* = the strongest frequency of the last octave by the 8× zero-padded reader, refined to 1e-13 (the value used for every phase); the second figure is own_cols.txt value / the 8× reader before the refinement.','',
 '## Last octave (2^21, 2^22]',hdr]
out+= [line(t,'A') for t,*_ in jobs]
out+=['','## Octave before (2^20, 2^21], at the same θ*',hdr]
out+= [line(t,'B') for t,*_ in jobs]
open('RESULT_table.md','w').write('\n'.join(out)+'\n')
print('\n'.join(out))
# extras
ex=['tag  n_late  R_late  n_prev  R_prev  w99_late/w99_prev  late outside prev 99% arc (about the prev centre)  low high']
for tag,*_ in jobs:
    r=R[tag];A=r['A'];B=r['B']
    # prev arc in absolute phase terms: [cB+lo, cB+hi]; late phases about cB
    th=r['th']
    m=np.fromfile(f'out/{tag}.bin',dtype=np.uint32).astype(np.int64); late=m[(m>2**21)&(m<=2**22)]
    d=((((th*late.astype(np.float64))%1.0)-B['c']+0.5)%1.0)-0.5
    ex.append('%s %d %.4f %d %.4f %.2f %.4f %.4f'%(tag,A['n'],A['R'],B['n'],B['R'],A['w99']/B['w99'],(d<B['lo']).mean(),(d>B['hi']).mean()))
open('extras.txt','w').write('\n'.join(ex)+'\n'); print('\n'.join(ex))
