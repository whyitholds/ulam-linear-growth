# known answers and a RED of prefix_model. Run from the work folder with ./prefix_model compiled. No term list is written to a file: the prefix is built in memory only.
import subprocess, math, numpy as np, os, sys
def run(args, env=None):
    e=dict(os.environ); e.update(env or {}); r=subprocess.run(args,capture_output=True,text=True,env=e); return r.stdout, r.stderr
def octs(t): return {int(l.split()[1]):float(l.split()[2]) for l in t.splitlines() if l.startswith('oct ')}
def prefix(a,b,K):
    T=[a,b]; cnt={a+b:1}; n=b
    while len(T)<K:
        n+=1
        if cnt.get(n,0)==1:
            for t in T: cnt[n+t]=cnt.get(n+t,0)+1
            T.append(n)
    return T
def direct(T,L,ce):   # O(N^2) recursion from the indicator of T on [1,L]
    N=1<<ce; g=np.zeros(N); S=set(T)
    for n in range(1,N):
        if n<=L: g[n]=1.0 if n in S else 0.0; continue
        h=(n+1)//2
        lam=float(np.dot(g[1:h],g[n-1:n-h:-1])) if n>2 else 0.0
        g[n]=lam*math.exp(-lam)
    return {j:g[(1 if j==0 else (1<<j)+1):min(N,(1<<(j+1))+1)].sum() for j in range(ce-1)}
ce=12
for (a,b,K) in [(1,2,40),(1,3,20),(2,3,20)]:
    T=prefix(a,b,K); L=T[-1]; d=direct(T,L,ce)
    o,e=run(['./prefix_model','1',f'u:{a}:{b}:{K}','0',str(ce)]); m=octs(o)
    md=max(abs(d[j]-m[j]) for j in range(ce-1))
    print(f'GATE prefix U({a},{b}) K={K} span L={L} (stderr: {e.strip()}): max |direct O(N^2) - prefix_model| over octaves 0..{ce-2} = {md:.2e}', 'PASS' if md<1e-4 and f'L={L}' in e else 'FAIL')
    if (a,b,K)==(1,2,40):
        T2=T[:]; T2[10]+=1 if T2[10]+1 not in T2 else 2   # RED: one element moved in the prefix
        d2=direct(T2,L,ce); md2=max(abs(d2[j]-m[j]) for j in range(ce-1))
        print(f'RED prefix U(1,2) K=40 with one element moved: max diff {md2:.2e}', 'RED-DETECTED' if md2>1e-3 else 'NOT-DETECTED')
print('known first terms of U(1,2) (in memory):', 'PASS' if prefix(1,2,12)==[1,2,3,4,6,8,11,13,16,18,26,28] else 'FAIL')
