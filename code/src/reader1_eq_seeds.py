from fractions import Fraction as F
from reader1_gen import gen
def tail_stats(B,N,L):
    isA,mem=gen(B,N); pre=[0]
    for i in range(1,N+1): pre.append(pre[-1]+isA[i])
    h=N//2
    w=[pre[y+L-1]-pre[y-1] for y in range(h,N-L+2)]
    return min(w),max(w),isA
# equality B={1..r}
for r in range(2,21):
    N=60*(r+1)+400
    mn,mx,isA=tail_stats(list(range(1,r+1)),N,r+1)
    # max window over all y > max(maxB,r)
    _,mx2,_=(None,None,None)
    print('r',r,'tail windows of r+1: min',mn,'max',mx)
