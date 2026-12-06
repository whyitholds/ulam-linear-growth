import random, itertools
from reader1_gen import gen
def runs_of(isA, N):
    out=[]; n=1
    while n<=N:
        if isA[n]:
            s=n
            while n+1<=N and isA[n+1]: n+=1
            out.append((s,n-s+1))
        n+=1
    return out
def lemma_viol(isA, mem, mB, s, r, N, clause=True):
    v=[]
    for n in mem:
        if n<=mB: continue
        lo,hi=max(1,n-s-r+1),n-s
        c=sum(1 for m in range(lo,hi+1) if isA[m] and (m>s+r-1 or not clause))
        if c>1: v.append(n)
    return v
def cor3_viol(isA,mB,s,r,N):
    L=s+r; y0=max(mB,s+r-1)+1; bad=0
    pre=[0]
    for i in range(1,N+1): pre.append(pre[-1]+isA[i])
    for y in range(y0,N-L+2):
        if pre[y+L-1]-pre[y-1]>s+1: bad+=1
    return bad
def thm1_viol(mem,mB,r):
    return [(a,b,c) for a,b,c in zip(mem,mem[1:],mem[2:]) if a>r and c>mB and c-a<=r]
random.seed(7); N=1500; tot=0; bad=0
worlds=[]
for r in range(1,25): worlds.append(list(range(1,r+1)))
for t in range(80):
    s=random.randint(1,12); r=random.randint(1,15)
    B=set(range(s,s+r))|set(random.sample(range(1,80),random.randint(0,5)))
    worlds.append(sorted(B))
for B in worlds:
    isA,mem=gen(B,N); mB=max(B)
    for (s,r) in runs_of(isA,N):
        if s+r-1>N//3: continue
        tot+=1
        if lemma_viol(isA,mem,mB,s,r,N) or cor3_viol(isA,mB,s,r,N): bad+=1; print('VIOL',B,s,r)
    if isA[1]:
        r=1
        while isA[r+1]: r+=1
        if thm1_viol(mem,mB,r): print('T1 VIOL',B)
print('runs tested',tot,'bad',bad)
# exhaustive B containing 1 inside [1,12]
cnt=0
for mask in range(1<<11):
    B=[1]+[i+2 for i in range(11) if mask>>i&1]
    isA,mem=gen(B,400); mB=max(B); r=1
    while isA[r+1]: r+=1
    assert not thm1_viol(mem,mB,r),B
    assert not lemma_viol(isA,mem,mB,1,r,400),B
    cnt+=1
print('exhaustive bases',cnt,'ok')
# remark: distinct summands used 'exactly at boundary m=s+r-1'?
isA,mem=gen([1,2],60)
for n in mem:
    if n<=2: continue
    ms=[m for m in range(max(1,n-4),n) if isA[m]]
    if len(ms)>1: print('U(1,2) n=',n,'window [n-4,n-1] members',ms)
