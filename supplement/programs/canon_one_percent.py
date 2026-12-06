# Certifies every one-percent pass/fail through one million for both r27 bracketed formulas and finds their last failures.
import csv
import gzip
from flint import arb, ctx

ctx.prec=100
pi=arb.pi()
A=arb(0)
last=[0,0,0]; first=[None,None,None]; bounds_at_last=[None,None,None]
with gzip.open("canon/prefix1m.csv.gz","rt") as src:
    rows=csv.reader(src); next(rows)
    for row in rows:
        n,lo,hi=map(int,row)
        p=arb(lo).union(arb(hi))/2**64
        A+=p
        if n<3: continue
        x=arb(n).log(); B=x.log()+pi.log()
        P=(x/(pi*n)).sqrt()*(1+B/(2*x))
        C=2*(n*x/pi).sqrt()*(1+(B-2)/(2*x))
        root=((x+B)/(pi*n)).sqrt()
        for j,err in enumerate([abs(P/p-1),abs(C/A-1),abs(root/p-1)]):
            if err<arb(1)/100:
                if first[j] is None: first[j]=n
            elif err>arb(1)/100:
                last[j]=n;bounds_at_last[j]=str(err)
            else: raise ValueError(f"ambiguous threshold at {n}, {err}")
print("bracketed point, cumulative, alternative root: first successes",first,"last violations",last,"absolute errors at last violations",bounds_at_last)
