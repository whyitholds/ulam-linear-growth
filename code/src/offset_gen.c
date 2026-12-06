// Exact generator for Ulam-type sequences from (a,b) with Gibbs' speed-up, plus exact capped r(n).
// usage: gen a b N K beta center h terms.bin r.u8
//   K=0: Ulam rule (term iff r==1);  K>=1: "<=K" crystal rule (term iff r<=K)
//   r(n) = #{ {u,v}: u<v both earlier terms, u+v=n }, capped at CAP = (K==0 ? 2 : K+1); written for 0..last.
// beta/center/h only split the work (exactness does not depend on them): "inner" = terms with
// circular phase distance |{beta*u} - center| <= h. Two inner terms sum to phase within 2h of 2*center.
// A candidate n whose phase is farther than 2h+2EPS from 2*center has every representation containing an
// outlier -> r(n) counted over outliers only. Otherwise brute force with early exit at CAP.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define EPS 1e-9
static long double B; static double C,H;
static inline double ph(long n){ long double x=B*(long double)n; return (double)(x-floorl(x)); }
static inline double cd(double x,double y){ double d=fabs(x-y); d-=floor(d); return d>0.5?1-d:d; }
static inline int inner(long n){ return cd(ph(n),C)<=H; }
int main(int argc,char**argv){
  if(argc<10){fprintf(stderr,"usage\n");return 2;}
  long a=atol(argv[1]),b=atol(argv[2]),N=atol(argv[3]); int K=atoi(argv[4]);
  B=strtold(argv[5],0); C=atof(argv[6]); H=atof(argv[7]);
  double C2=2*C; C2-=floor(C2);
  int CAP=(K==0?2:K+1);
  long maxv=N*60+1000;
  unsigned char*isU=calloc(maxv+1,1), *r=calloc(maxv+1,1);
  long*t=malloc(N*sizeof(long)); long*out=malloc(N*sizeof(long)); long no=0;
  t[0]=a;t[1]=b;isU[a]=isU[b]=1; long k=2;
  for(int i=0;i<2;i++) if(!inner(t[i])) out[no++]=t[i];
  long fast=0,slow=0; long c;
  for(c=1;c<=b;c++){ int rr=0; for(long i=0;i<2;i++){long u=t[i],v=c-u; if(v>u&&v<=maxv&&isU[v]) rr++;} r[c]=rr; }
  // r for c<=b computed only over {a,b} (sums a+b > b anyway)
  c=b+1;
  while(k<N){
    if(c>=maxv){fprintf(stderr,"overflow\n");return 1;}
    double p=ph(c); int rr=0;
    if(cd(p,C2)>2*H+2*EPS){
      fast++;
      for(long i=0;i<no && rr<CAP;i++){long o=out[i]; long v=c-o; if(v<=0)break; if(v==o||!isU[v])continue;
        if(inner(v)) rr++; else if(o<v) rr++; }
    } else {
      slow++;
      for(long i=0;i<k && rr<CAP;i++){long u=t[i]; long v=c-u; if(v<=u)break; if(isU[v]) rr++;}
    }
    r[c]=rr;
    int take = (K==0)? (rr==1) : (rr<=K);
    if(take){ t[k++]=c; isU[c]=1; if(!inner(c)) out[no++]=c; }
    c++;
  }
  FILE*f=fopen(argv[8],"wb"); fwrite(t,sizeof(long),N,f); fclose(f);
  f=fopen(argv[9],"wb"); fwrite(r,1,t[N-1]+1,f); fclose(f);
  fprintf(stderr,"(%ld,%ld) K=%d N=%ld last=%ld outliers=%ld fast=%ld slow=%ld\n",a,b,K,N,t[N-1],no,fast,slow);
  return 0;}
