# Independently check the canonical interval prefix, finite residuals, splice error and explicit stability constants.
from decimal import Decimal, localcontext
import csv
import gzip
import math
from pathlib import Path
import numpy as np
from flint import arb
from tail_intervals import enclosure,masses

ROOT=Path(__file__).resolve().parents[1]; M=10**6; K=2048; S=2**64
P=ROOT/'canon/prefix1m.csv.gz'
with gzip.open(P,'rt') as f:
    rows=csv.reader(f);next(rows)
    mid=np.zeros(M+1)
    p=[Decimal(0),Decimal(1),Decimal(1)]
    maxwidth=0
    with localcontext() as cx:
        cx.prec=105
        for n,(k,lo,hi) in enumerate(rows,1):
            k,lo,hi=int(k),int(lo),int(hi)
            assert k==n and lo<=hi
            maxwidth=max(maxwidth,hi-lo)
            mid[n]=(lo+hi)/(2*S)
            if 2<n<=1024:
                lam=sum(p[i]*p[n-i] for i in range(1,(n+1)//2))
                p.append(lam*(-lam).exp())
                assert lo<=p[n]*S<=hi
print('Rows',n,'max disk width in 2^-64 units',maxwidth,'Decimal direct prefix checked to 1024.')
mu=-2*math.log(2); kap=math.pi**2/8; C=1-mu-kap
E=2*mu+kap+(mu**2+math.pi**2/3)/2+7*1.202056903159594/4
def base(k):
    t=np.maximum(k,16)
    x=np.log(t);b=np.log(x)+math.log(math.pi)
    D=(-b/2+C)*b+E
    q=x+b+(b+mu+kap+D/x)/x
    return np.sqrt(q/(math.pi*t))
g16=float(base(16));ratio=float(base(17))/g16
def profile(k):
    a=np.asarray(k)
    return np.where(a<16,g16*ratio**(np.minimum(a,16)-16),base(a))
head=masses(P)
for n in [M+1,M+2,1100000,1500000,2000000,4000000,8000000]:
    lK=lM=0.
    for first in range(1,(n+1)//2,200000):
        k=np.arange(first,min((n+1)//2,first+200000),dtype=np.int64)
        t=n-k;gk=profile(k);gt=profile(t)
        for cut in [K,M]:
            ak=np.where(k<=cut,mid[np.minimum(k,M)],gk)
            at=np.where(t<=cut,mid[np.minimum(t,M)],gt)
            v=float(np.sum(ak*at))
            if cut==K:lK+=v
            else:lM+=v
    x=math.log(n)
    residual=lambda z:x*(math.log(z)-z-math.log(profile(n)))
    exact_x=arb(n).log(); enc=enclosure(exact_x,exact_x,head)
    rK=residual(lK);rM=residual(lM)
    assert float(enc.lower())<rK<float(enc.upper()) and abs(rM)<.045 and lM>8
    print(n,'K defect',format(rK,'.8f'),'within',str(enc),'M defect',format(rM,'.8f'),'x|delta lambda|',format(x*abs(lM-lK),'.8f'))
m=math.log(M);d=.26
row=4*1.024*.413*M**(-1/6)/(.75**1.5*math.sqrt(1-M**(-1/3)))*.8*5**(-.25)
beta=.413*math.pi*2**(1/m)/(1-1/m)
contact=1.004*.045*(1+1.48*1.024/.854)+1.024*2.48*(.7365*d*d+1.051*d*.0024*3.21+1.051*.0024**2*(d+d*d/(2*m)))
print('Kernel excess, beta bound and contact RHS',row,beta,contact)
