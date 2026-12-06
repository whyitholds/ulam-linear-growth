# Certifies a sharper uniform two-term-orbit error by enclosing the signed finite-head convolution on overlapping parameter intervals.
import argparse
import csv
import gzip
from pathlib import Path
from flint import arb
from canon_measure import configure
from tail_intervals import enclosure, masses, g

M=10**6
K=2048
smooth=configure(16,2)
head_at_16=smooth(16)
head_ratio=smooth(17)/head_at_16

def grouped(path):
    result=[]
    with gzip.open(path,'rt') as src:
        rows=csv.reader(src); next(rows)
        for _ in range(K): next(rows)
        a=K+1
        while a<=M:
            size=max(4,min(4096,(M-a+1)//16))
            b=min(M,a+size-1)
            mass=arb(0)
            for k in range(a,b+1):
                n,lo,hi=map(int,next(rows)); assert n==k
                v=arb(lo).union(arb(hi))/2**64-smooth(k)
                assert v>0, (k,v)
                mass+=v
            result.append((a,b,mass))
            a=b+1
    return result

def kernel(t):
    if t>=16: return g(t.log())
    head=head_at_16*head_ratio**(t-16)
    return head if t<16 else head.union(g(t.log()))

def delta(lo,hi,bins):
    # x times the difference of the two unordered means; the extra head-head terms need only be retained when n<=2M.
    bottom=max(arb(M+1),lo.exp().lower())
    top=hi.exp().upper()
    if lo>=40:
        upper=hi*arb('.455')*g((bottom-M).log())
        return arb(0).union(upper)
    total=arb(0)
    for a,b,mass in bins:
        left=kernel(bottom-b)
        right=kernel(top-a)
        total+=mass*right.union(left)
    total*=lo.union(hi)
    if bottom<=2*M: total+=arb(0,arb('.0000081'))
    return total

def check(lo,hi,head,bins,tol,stats):
    if hi<14 and hi.exp().upper()<M+1:
        return
    defect=enclosure(lo,hi,head)
    correction=delta(lo,hi,bins)
    # The previously proved residual puts both means above 8 for every integer in scope.
    upper=defect+arb(-1).union(arb(-7)/8)*correction
    if upper.is_finite() and upper.abs_upper()<tol:
        stats[0]+=1
        stats[1]=max(stats[1],float(upper.abs_upper()))
        return
    if hi-lo<arb(1)/2**19: raise ValueError(f"box {lo}..{hi} gives {upper}, original {defect}, correction {correction}")
    mid=(lo+hi)/2
    check(lo,mid,head,bins,tol,stats)
    check(mid,hi,head,bins,tol,stats)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('start'); parser.add_argument('stop')
    parser.add_argument('--tol',default='.008')
    parser.add_argument('--prefix',default='canon/prefix1m.csv.gz')
    args=parser.parse_args()
    lo=arb(args.start); stop=arb(args.stop)
    head=masses(Path(args.prefix)); bins=grouped(args.prefix) if lo<40 else []
    stats=[0,0.]
    while lo<stop:
        if lo<128: hi=min(lo+arb(1)/8,stop,arb(128))
        else: hi=min(lo+2**(int(float(lo)).bit_length()-8),stop)
        check(lo,hi,head,bins,arb(args.tol),stats);lo=hi
    print(args.start,args.stop,'signed boxes',stats[0],'maximum',format(stats[1],'.10g'),flush=True)
