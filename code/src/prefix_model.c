// model.c — the random-model recursion (Wunderlich 1971, as given in the note), generalised to exactly-s:
//   f(k) = 1 for basis members, 0 for other k <= L;  for n > L:
//   lam(n) = sum over unordered pairs k < n-k of f(k) f(n-k);   f(n) = lam^s e^{-lam} / s!
// computed online by divide and conquer with FFT convolutions (O(N log^2 N)); leaves of 64 done directly.
// usage: model s BASIS seed capexp      (BASIS as in grow2.c; the same draw, so the same basis)
//        model check s BASIS seed capexp (also runs the direct O(N^2) recursion and prints the max abs difference)
//        model planted_log C capexp      (deterministic set with density C*sqrt(ln n / n): n is a member when the
//                                         running sum of the density crosses an integer)
// prints 'oct j sum_f' (expected members on (2^j, 2^(j+1)]) and 'lam j mean_lam'.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <complex.h>
static uint64_t sm_state;
static uint64_t splitmix(void){uint64_t z=(sm_state+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
static double urand(void){return (splitmix()>>11)*(1.0/9007199254740992.0);}
static int octave_of(uint64_t n){ if(n<=2) return 0; return 63-__builtin_clzll(n-1); }
typedef double complex cd;
static void fft(cd*a,size_t n,int inv){ // iterative radix-2
  for(size_t i=1,j=0;i<n;i++){ size_t bit=n>>1; for(;j&bit;bit>>=1) j^=bit; j^=bit; if(i<j){cd t=a[i];a[i]=a[j];a[j]=t;} }
  for(size_t len=2;len<=n;len<<=1){ double ang=2*M_PI/len*(inv?1:-1); size_t h=len/2;
    cd *w=malloc(h*sizeof(cd)); for(size_t k=0;k<h;k++) w[k]=cos(ang*k)+I*sin(ang*k);
    for(size_t i=0;i<n;i+=len) for(size_t k=0;k<h;k++){ cd u=a[i+k], v=a[i+k+h]*w[k]; a[i+k]=u+v; a[i+k+h]=u-v; }
    free(w); }
  if(inv) for(size_t i=0;i<n;i++) a[i]/=n; }
static double *f,*sf; static int L,S; static uint8_t *isb; static double sfact;
static double finalize(uint64_t n){ if(n<=(uint64_t)L) return isb[n]?1.0:0.0;
  double lam=(sf[n]-((n%2==0)?f[n/2]*f[n/2]:0))/2; if(lam<0) lam=0; return (S==0?1.0:pow(lam,S))*exp(-lam)/sfact; }
// add conv(A[0..na), B[0..nb)) shifted by 'off' (index i+j+off) times mult into sf[lo..hi)
static void addconv(const double*A,size_t na,const double*B,size_t nb,uint64_t off,double mult,uint64_t lo,uint64_t hi){
  size_t need=na+nb-1, n=1; while(n<need) n<<=1;
  if(na*nb<=1<<16){ for(size_t i=0;i<na;i++) if(A[i]!=0) for(size_t j=0;j<nb;j++){ uint64_t t=i+j+off; if(t>=lo&&t<hi) sf[t]+=mult*A[i]*B[j]; } return; }
  cd*x=calloc(n,sizeof(cd)),*y=calloc(n,sizeof(cd)); for(size_t i=0;i<na;i++) x[i]=A[i]; for(size_t j=0;j<nb;j++) y[j]=B[j];
  fft(x,n,0); fft(y,n,0); for(size_t i=0;i<n;i++) x[i]*=y[i]; fft(x,n,1);
  for(size_t t=0;t<need;t++){ uint64_t g=t+off; if(g>=lo&&g<hi) sf[g]+=mult*creal(x[t]); } free(x); free(y); }
static void cdq(uint64_t l,uint64_t r){
  if(r-l<=64){ for(uint64_t n=l;n<r;n++){ if(n==0){f[0]=0;continue;}
      if(l==0){ for(uint64_t i=1;i<n;i++) sf[n]+=f[i]*f[n-i]; } // all ordered pairs
      else { for(uint64_t i=l;i<n;i++) sf[n]+=2*f[i]*f[n-i]; }
      f[n]=finalize(n); } return; }
  uint64_t m=(l+r)/2; cdq(l,m);
  if(l==0) addconv(f,m,f,m,0,1.0,m,r); else addconv(f+l,m-l,f,r-l,l,2.0,m,r);
  cdq(m,r); }
static void make_basis(const char*bs){ int K; double p=1;
  if(bs[0]=='f'){ L=atoi(bs+2); const char*path=strchr(bs+2,':')+1; isb=calloc(L+2,1); FILE*q=fopen(path,"rb"); if(!q||fread(isb+1,1,L,q)!=(size_t)L){perror("basis file");exit(2);} fclose(q); goto dumpb; }  // ADDED: basis b in 1..L from a byte file
  if(bs[0]=='u'){ int a_,b_,Kk,rm=-1; if(sscanf(bs+2,"%d:%d:%d:%d",&a_,&b_,&Kk,&rm)<3){exit(2);} // ADDED: u:a:b:K = the first K terms of U(a,b) generated here by the rule (never written out); L = the K-th term
    size_t cap=(size_t)Kk*64+1000; uint8_t*cn=calloc(cap,1); int*tm=malloc(sizeof(int)*(Kk+2)); int nt=0; tm[nt++]=a_; for(int i=0;i<nt;i++){} tm[nt++]=b_; cn[a_+b_]=1;
    for(long n=b_+1;nt<Kk;n++){ if((size_t)n>=cap){fprintf(stderr,"cap\n");exit(2);} if(cn[n]==1){ tm[nt++]=(int)n; for(int i=0;i<nt-1;i++){ size_t t=(size_t)n+tm[i]; if(t<cap&&cn[t]<2) cn[t]++; } } }
    L=tm[Kk-1]; isb=calloc(L+2,1); for(int i=0;i<Kk;i++) isb[tm[i]]=1; if(rm>=0) isb[tm[rm]]=0; /* RED only: u:a:b:K:r drops the r-th term (0-based) */ free(cn); free(tm); fprintf(stderr,"prefix U(%d,%d) K=%d span L=%d\n",a_,b_,Kk,L); goto dumpb; }
  if(bs[0]=='q'){ int Kk,sd; if(sscanf(bs+2,"%d:%d:%d",&L,&Kk,&sd)!=3){exit(2);} // ADDED: q:L:K:seed = K distinct integers drawn uniformly from [1,L] (the arm: same size and span, no terms)
    isb=calloc(L+2,1); uint64_t save=sm_state; sm_state=(uint64_t)sd*7919ULL+12345ULL; int*ar=malloc(sizeof(int)*L); for(int i=0;i<L;i++) ar[i]=i+1;
    for(int i=0;i<Kk;i++){ int j=i+(int)(urand()*(L-i)); int t=ar[i]; ar[i]=ar[j]; ar[j]=t; isb[ar[i]]=1; } free(ar); sm_state=save; goto dumpb; }
  if(bs[0]=='k'){K=atoi(bs+2);L=K;} else if(bs[0]=='a'){L=atoi(bs+2);} else {L=atoi(bs+2); p=atof(strchr(bs+2,':')+1);}
  isb=calloc(L+2,1); for(int b=1;b<=L;b++){ int in=(bs[0]!='r'||p>=1.0)?1:(urand()<p); isb[b]=in; }
  dumpb: if(getenv("DUMPB")){ FILE*q=fopen(getenv("DUMPB"),"wb"); fwrite(isb+1,1,L,q); fclose(q); } }  // ADDED: DUMPB=path writes the basis indicator
int main(int argc,char**argv){
  if(!strcmp(argv[1],"planted_log")){ double C=atof(argv[2]); int ce=atoi(argv[3]); uint64_t cap=1ULL<<ce; long long oc[64]={0};
    double acc=0; for(uint64_t n=2;n<=cap;n++){ double before=acc; acc+=C*sqrt(log((double)n)/n); if(floor(acc)>floor(before)) oc[octave_of(n)]++; }
    for(int j=0;j<ce;j++) printf("oct %d %lld\n",j,oc[j]); return 0; }
  int chk=!strcmp(argv[1],"check"); int a=chk?2:1;
  S=atoi(argv[a]); sm_state=strtoull(argv[a+2],0,10); int ce=atoi(argv[a+3]); make_basis(argv[a+1]);
  sfact=1; for(int i=2;i<=S;i++) sfact*=i;
  uint64_t N=1ULL<<ce; f=calloc(N+1,sizeof(double)); sf=calloc(N+1,sizeof(double));
  cdq(0,N);
  if(chk){ double *g=calloc(N,sizeof(double)), md=0; for(uint64_t n=1;n<N;n++){ if(n<=(uint64_t)L){g[n]=isb[n];continue;}
      double lam=0; for(uint64_t k=1;2*k<n;k++) lam+=g[k]*g[n-k]; g[n]=(S==0?1.0:pow(lam,S))*exp(-lam)/sfact; double d=fabs(g[n]-f[n]); if(d>md) md=d; }
    printf("check maxabsdiff %.3e\n",md); }
  if(getenv("DUMPF")){ uint64_t lo=strtoull(getenv("DUMPLO"),0,10), hi=strtoull(getenv("DUMPHI"),0,10); FILE*q=fopen(getenv("DUMPF"),"wb"); fwrite(f+lo+1,sizeof(double),hi-lo,q); fclose(q); }  // ADDED: DUMPF=path DUMPLO DUMPHI: p(n) for n in (lo,hi], float64
  double so[64]={0}, sl[64]={0}; for(uint64_t n=1;n<N;n++){ int j=octave_of(n); so[j]+=f[n]; if(n>(uint64_t)L) sl[j]+=(sf[n]-((n%2==0)?f[n/2]*f[n/2]:0))/2; }
  printf("model s %d basis %s seed %s L %d N %llu\n",S,argv[a+1],argv[a+2],L,(unsigned long long)N);
  for(int j=0;j<ce-1;j++) printf("oct %d %.6f\n",j,so[j]);
  for(int j=0;j<ce-1;j++) if((1ULL<<j)>=(uint64_t)L) printf("lam %d %.4f\n",j,sl[j]/(double)(1ULL<<j));
  return 0; }
