# Bounds the pointwise scaled errors and signed/absolute prefix errors for the canonical dyadic interval certificate against g.
import argparse
import csv
import gzip
from flint import ctx, arb

def configure(splice,order=1):
    pi=arb.pi()
    logpi=pi.log()
    mu=-2*arb(2).log()
    kappa=pi**2/8
    zeta3=arb(3).zeta()
    def smooth(n):
        x=arb(n).log()
        b=x.log()+logpi
        q=x+b+(b+mu+kappa)/x
        if order==2:
            d=-b*b/2+(1-mu-kappa)*b+2*mu+kappa+(mu*mu+pi*pi/3)/2+7*zeta3/4
            q+=d/(x*x)
        return (q/(pi*n)).sqrt()
    g0=smooth(splice)
    ratio=smooth(splice+1)/g0
    return lambda n: g0*ratio**(n-splice) if n<splice else smooth(n)

def outdecimal(x, upper,places=12):
    a=x*10**places
    k=int(a.upper().ceil().unique_fmpz() if upper else a.lower().floor().unique_fmpz())
    return '{}{}.{:0{places}d}'.format('-' if k<0 else '',abs(k)//10**places,abs(k)%10**places,places=places)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('prefix')
    p.add_argument('--splice',type=int,default=16)
    p.add_argument('--order',type=int,choices=[1,2],default=1)
    p.add_argument('--target',type=int,default=0)
    p.add_argument('--ends',default='16,100,1000,10000,100000,1000000')
    args=p.parse_args()
    ctx.prec=128
    g=configure(args.splice,args.order)
    weightlog=arb(args.target).log() if args.target else arb(0)
    with gzip.open(args.prefix,'rt') as stream:
        rows=csv.reader(stream)
        header=next(rows)
        precision=int(header[1].split('^')[1])
        scale=1<<precision
        ends=set(map(int,args.ends.split(',')))
        max_scaled=arb(0)
        sumerr=abs_sum=weighted=arb(0)
        max_dyad_width=0
        start=1
        print('lo,hi,sup_log_n_abs_p_over_g_minus_1,signed_lo,signed_hi,abs_sum_upper,max_source_width_units,weighted_abs_sum_upper')
        for ns,ls,us in rows:
            n,l,u=int(ns),int(ls),int(us)
            max_dyad_width=max(max_dyad_width,u-l)
            pi=arb(l).union(arb(u))/scale
            gi=g(n)
            err=pi-gi
            if args.target and n<args.target:
                weighted+=abs(err)*g(args.target-n)*weightlog
            scaled=arb(n).log()*abs(err)/gi
            max_scaled=max(max_scaled,scaled.upper())
            abs_sum+=abs(err)
            sumerr+=err
            if n in ends:
                print(start,n,outdecimal(max_scaled,True),outdecimal(sumerr,False),
                      outdecimal(sumerr,True),outdecimal(abs_sum,True),max_dyad_width,outdecimal(weighted,True),sep=',')
                max_scaled=sumerr=abs_sum=weighted=arb(0)
                max_dyad_width=0
                start=n+1
