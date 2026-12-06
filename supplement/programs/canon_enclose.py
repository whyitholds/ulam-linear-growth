# Certifies the canonical seed (1,2) recursion by exact integer endpoint convolutions and outward-rounded Arb evaluation.
import argparse
import csv
import gzip
from pathlib import Path
from flint import arb, ctx, fmpz_poly

def lower_int(x):
    return int(x.lower().floor().unique_fmpz())

def upper_int(x):
    return int(x.upper().ceil().unique_fmpz())

def enclose(limit, bits, keep, out):
    scale = 1 << bits
    ctx.prec = bits + 48
    # P bounds are integers in units 1/scale. Convolution bounds have units 1/scale^2.
    lower = [0]*(limit+1)
    upper = [0]*(limit+1)
    lam_lo = [0]*(limit+1)
    lam_hi = [0]*(limit+1)
    polynomials = {}
    lower[1]=lower[2]=upper[1]=upper[2]=scale
    max_width=0
    with gzip.open(out,'wt') as stream:
        writer=csv.writer(stream)
        writer.writerow(['n',f'p_lo_times_2^{keep}',f'p_hi_times_2^{keep}'])
        for n in range(1,limit+1):
            if n>2:
                a,b=lam_lo[n],lam_hi[n]
                assert 0<a<=b
                x=arb(a)/scale**2
                y=arb(b)/scale**2
                fx=x*(-x).exp()
                fy=y*(-y).exp()
                # F ascends to lambda=1, then descends. Check both endpoints and the peak.
                lower[n]=min(lower_int(fx*scale),lower_int(fy*scale))
                upper[n]=max(upper_int(fx*scale),upper_int(fy*scale))
                if a<scale**2<b:
                    upper[n]=max(upper[n],upper_int(arb(-1).exp()*scale))
                assert 0<lower[n]<=upper[n]<=scale, (n,'raise --bits')
                lam_lo[n]=lam_hi[n]=0
            width=upper[n]-lower[n]
            max_width=max(max_width,width)
            if n&(n-1)==0 or n==limit:
                print(n, 'absolute width <= 2^',(max_width.bit_length()-bits) if max_width else '-infty',flush=True)
            writer.writerow([n,lower[n]>>(bits-keep),-((-upper[n])>>(bits-keep))])
            if n==limit:
                break
            b=1
            while (n+1)%b==0 and n+1>=2*b:
                t=n+1-b
                nout=min(2*b-1,limit-n)
                if b<=8 or nout==1:
                    for i in range(b,2*b):
                        start=max(t,i+1)
                        stop=min(n,limit-i)
                        for j in range(start,stop+1):
                            lam_lo[i+j]+=lower[i]*lower[j]
                            lam_hi[i+j]+=upper[i]*upper[j]
                else:
                    for side,p,lam in [('lo',lower,lam_lo),('hi',upper,lam_hi)]:
                        current=fmpz_poly(p[t:t+b])
                        if t==b:
                            polynomials[side,b]=current
                        product=current*polynomials[side,b]
                        if t==b:
                            for j in range(nout):
                                value=int(product[j])
                                if j%2==0: value-=p[b+j//2]**2
                                lam[n+1+j]+=value//2
                        else:
                            for j in range(nout):
                                lam[n+1+j]+=int(product[j])
                b*=2
    return max_width

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--limit',type=int,default=100000)
    parser.add_argument('--bits',type=int,default=768)
    parser.add_argument('--keep',type=int,default=64)
    parser.add_argument('--out',type=Path,default=Path('canon/prefix.csv.gz'))
    a=parser.parse_args()
    assert 2<=a.limit and 1<=a.keep<=a.bits
    enclose(a.limit,a.bits,a.keep,a.out)
