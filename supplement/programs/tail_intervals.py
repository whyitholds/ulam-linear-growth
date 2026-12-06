# Certifies the continuous-parameter residual of the comparison profile, including discrete lattice, finite seed and quadrature errors, by real Arb interval arithmetic.
import argparse
import csv
import gzip
from math import comb
from pathlib import Path
from flint import arb, ctx

ctx.prec = 100
K = 2048
pi = arb.pi()
mu = -2*arb(2).log()
kap = pi**2/8
c = pi.log()
beta = 1-mu-kap
ec = 2*mu+kap+(mu**2+pi**2/3)/2+7*arb(3).zeta()/4
order = 10
gauss = [arb.legendre_p_root(order,k,weight=True) for k in range(order)]
panels = {}

def D(B):
    return (-B/2+beta)*B+ec

def Q(x):
    B = x.log()+c
    return x+B+(B+mu+kap+D(B)/x)/x

def g(x): # argument is log n
    return (Q(x)/pi).sqrt()*(-x/2).exp()

def data(z,wgt):
    v = -(-z).exp().log1p()
    u = v-z
    return u,v,wgt/(pi*(z/2).cosh())

def panel(a,b):
    return [data((a+b+(b-a)*s)/2,w*(b-a)/2) for s,w in gauss]

def fixed(i):
    if i not in panels:
        panels[i]=panel(arb(i)/2,arb(i+1)/2)
    return panels[i]

def ratio(t):
    # log(1+t)/t decreases on (-1,infinity), including its removable value 1 at zero.
    def end(e):
        return arb(1) if e==0 else e.log1p()/e
    return end(t.lower()).union(end(t.upper()))

def terms(x, invx, B, u,v, high):
    def shifted(z):
        a=z*invx
        l=a.log1p()
        b=B+l
        h=(b+mu+kap+D(b)*invx/(1+a))/(1+a)
        small=l+h*invx
        if high:
            big=z*ratio(a)+h
        else:
            big=small
        return small,big,1+a+(B+small)*invx
    tu,bu,qu=shifted(u)
    tv,bv,qv=shifted(v)
    diff=(u-v+tu-tv)/(qu.sqrt()+qv.sqrt())
    if high:
        return (bu+bv-diff**2)/2
    return (u+v+bu+bv-diff**2*invx)/2

def masses(path):
    result=[]
    with gzip.open(path,'rt') as f:
        rows=csv.reader(f); next(rows)
        for a in range(1,K+1,64):
            lo=hi=0
            for k in range(a,a+64):
                n,l,h=map(int,next(rows)); assert n==k
                lo+=l; hi+=h
            result.append((a,a+63,arb(lo).union(arb(hi))/2**64))
    return result

def enclosure(lo,hi,head):
    x=lo.union(hi); invx=1/x; B=x.log()+c
    seed=K+arb(1)/2
    ell=x-seed.log()+(-seed*(-x).exp()).log1p()
    high = lo>=128
    if high:
        cut=arb(100); count=200
    else:
        cut=ell; count=int((2*cut.lower()).floor().unique_fmpz())
    total=arb(0)
    for i in range(count):
        for u,v,w in fixed(i):
            total+=w*terms(x,invx,B,u,v,high)
    if not high:
        a=arb(count)/2
        pieces=int(((cut-a).upper()*2).ceil().unique_fmpz())
        for i in range(pieces):
            for u,v,w in panel(a+(cut-a)*i/pieces,a+(cut-a)*(i+1)/pieces):
                total+=w*terms(x,invx,B,u,v,False)
    # Cauchy on complex z-disks of radius one, then the order-10 Gauss remainder on panels of length <=1/2.
    qe = 20*(hi+10)**2 * cut.upper() / (2**(2*order)*(2*order+1)*comb(2*order,order)**2)
    total+=arb(0,qe.upper())
    if high:
        # For 128<=x<=10^6 the weighted omitted z>100 integral and the head are <1e-7 in Z=x(2lambda-x-B-mu).
        assert hi<=10**6
        Z=total+arb(0,arb('0.0000001'))
        y=B+mu+Z*invx
        q=B+(B+mu+kap+D(B)*invx)*invx
        res=(-Z+2*y*ratio(y*invx)-q*ratio(q*invx))/2
    else:
        old=arb(0)
        for k0,k1,m in head:
            k=arb(k0).union(arb(k1))
            old+=m*g(x+(-k*(-x).exp()).log1p())
        tail=4/pi*(-ell/2).exp().atan()
        d=2*old+total-(x+B)*tail
        res=x/2*(mu-d+2*((B+d)*invx).log1p()-((B+(B+mu+kap+D(B)*invx)*invx)*invx).log1p())
    # For a decreasing half-pair integrand, sum vs integral from K+1/2 to n/2 costs at most one rectangle at each endpoint.
    lattice=g(arb(K).log())*g(x+(-K*(-x).exp()).log1p())+g(x-arb(2).log()-arb('0.001'))**2
    # Mean-value bound |d log(phi)/d lambda|<=1 on lambda>=1. The large lambda bound follows also from the middle quarter.
    return res+arb(0,(x*lattice).upper())

def check(lo,hi,head,tol,stats):
    r=enclosure(lo,hi,head)
    if r.is_finite() and r.abs_upper()<tol:
        stats[0]+=1
        stats[1]=max(stats[1],float(r.abs_upper()))
        return
    if hi-lo<arb(1)/2**18:
        raise ValueError(f"failed finite comparison at {lo} -- {hi}, residual {r}")
    mid=(lo+hi)/2
    check(lo,mid,head,tol,stats)
    check(mid,hi,head,tol,stats)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('start')
    parser.add_argument('stop')
    parser.add_argument('--tol',default='.022')
    parser.add_argument('--prefix',default='canon/prefix1m.csv.gz')
    args=parser.parse_args()
    head=masses(Path(args.prefix)); lo=arb(args.start); stop=arb(args.stop)
    stats=[0,0.]
    while lo<stop:
        # Use dyadic baseline panels to keep the interval partition reproducible.
        if lo<128: hi=min(lo+arb(1)/8,stop,arb(128))
        else: hi=min(lo+2**(int(float(lo)).bit_length()-8),stop)
        check(lo,hi,head,arb(args.tol),stats)
        lo=hi
    print(args.start,args.stop,'certified boxes',stats[0],'max outward radius-bound',format(stats[1],'.10g'),flush=True)
