import numpy as np
from fractions import Fraction as F
def maxdens(s,r):
    K=s+r-1; V=1<<K
    # state bits: bit i = membership of position n-1-i (i=0..K-1)
    src=[];dst=[];w=[]
    for st in range(V):
        for b in (0,1):
            if b:
                c=sum((st>>(i))&1 for i in range(s-1,K))  # positions n-s..n-K
                if c>1: continue
            src.append(st);dst.append(((st<<1)|b)&(V-1));w.append(b)
    src=np.array(src);dst=np.array(dst);w=np.array(w,dtype=float)
    NEG=-1e18
    D=np.full((V+1,V),NEG); D[0,:]=0.0  # start anywhere
    for k in range(1,V+1):
        cand=D[k-1,src]+w
        row=np.full(V,NEG); np.maximum.at(row,dst,cand); D[k]=row
    best=-1
    for v in range(V):
        if D[V,v]<=NEG/2: continue
        m=min((D[V,v]-D[k,v])/(V-k) for k in range(V) if D[k,v]>NEG/2)
        best=max(best,m)
    return best
for s in range(1,6):
    for r in range(1,12-s):
        if s+r-1>10: continue
        m=maxdens(s,r); g=F(m).limit_denominator(60)
        pred=F(s+1,r+2*s-1)
        print(s,r,g,'(s+1)/(r+2s-1)=',pred,'(s+1)/(s+r)=',F(s+1,s+r), 'EQ' if g==pred else '')
