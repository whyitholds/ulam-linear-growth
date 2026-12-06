from fractions import Fraction as F
from reader1_gen import gen
def period_density(B,N):
    isA,mem=gen(B,N)
    t=[n for n in mem if n>N//2]
    # find period of the difference sequence in the tail
    d=[b-a for a,b in zip(t,t[1:])]
    for p in range(1,len(d)//3):
        if all(d[i]==d[i+p] for i in range(len(d)-p)):
            return F(p, sum(d[:p]))
    return None
for (s,r) in [(2,9),(2,14),(2,20),(3,12),(4,30),(5,38),(6,46),(7,54),(8,62),(9,70),(2,5),(3,5)]:
    N=200*(r+3*s)+2000
    dens=period_density(list(range(s,s+r)),N)
    f=F(s+1,r+3*s-2)
    print(f's={s} r={r} density={dens} formula={f} 2/(r+1)={F(2,r+1)} (s+1)/(s+r)={F(s+1,s+r)} exceeds2/(r+1)={dens is not None and dens>F(2,r+1)}')
r=5
print('B=1..5 density', period_density(list(range(1,6)),20000))
