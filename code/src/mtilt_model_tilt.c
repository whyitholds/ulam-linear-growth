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
static double *f,*sf; static int L,S=1; static double *prof; static int RED=0;
static double finalize(uint64_t n){ if(n<=(uint64_t)L) return prof[n];
  double lam=(sf[n]-((n%2==0&&!RED)?f[n/2]*f[n/2]:0))/2; if(RED&&n%2==0) lam+=f[n/2]*f[n/2]/2; if(lam<0) lam=0; return lam*exp(-lam); }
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

static uint64_t octave_hi(uint64_t n){return octave_of(n);}
// profile on [1,L]: p*(1 - sgn*a*cos(2 pi th0 n)), sgn=+1 'minus' (opposite zero), sgn=-1 'plus'
// usage: model_tilt L p a th0 minus|plus capexp [check]
int main(int argc,char**argv){
  L=atoi(argv[1]); double p=atof(argv[2]), a=atof(argv[3]), th0=atof(argv[4]); int sg=!strcmp(argv[5],"minus")?1:-1;
  int ce=atoi(argv[6]); int chk=argc>7&&!strcmp(argv[7],"check"); RED=(argc>7&&!strcmp(argv[7],"red"));
  prof=calloc(L+2,sizeof(double)); for(int n=1;n<=L;n++) prof[n]=p*(1.0-sg*a*cos(2*M_PI*th0*n));
  uint64_t N=1ULL<<ce; f=calloc(N+1,sizeof(double)); sf=calloc(N+1,sizeof(double));
  cdq(0,N);
  if(chk){ double *g=calloc(N,sizeof(double)), md=0; for(uint64_t n=1;n<N&&n<=20000;n++){ if(n<=(uint64_t)L){g[n]=prof[n];continue;}
      double lam=0; for(uint64_t k=1;2*k<n;k++) lam+=g[k]*g[n-k]; g[n]=lam*exp(-lam); double d=fabs(g[n]-f[n]); if(d>md) md=d; }
    printf("check maxabsdiff %.3e (n<=20000)\n",md); }
  printf("tilt L %d p %g a %g th0 %g sign %s N %llu\n",L,p,a,th0,argv[5],(unsigned long long)N);
  double so[64]={0}; for(uint64_t n=1;n<N;n++) so[octave_of(n)]+=f[n];
  for(int j=0;j<ce-1;j++) printf("oct %d %.8f\n",j,so[j]);
  // frequency readings: windows (N/2,N) and (N/4,N), weights f[n]
  if(!chk){
   size_t M=2*N; cd*z=malloc(M*sizeof(cd));
   for(int w=1;w<=2;w++){ uint64_t lo=(w==1)?N/2:N/4; memset(z,0,M*sizeof(cd)); double sw=0;
     for(uint64_t n=lo+1;n<N;n++){ z[n]=f[n]; sw+=f[n]; }
     fft(z,M,0); double thmin=1e-5; size_t imin=(size_t)ceil(thmin*M);
     // top three separated peaks in (thmin,0.5]: argmax, mask +-16 grid bins, repeat
     double best[3]={0,0,0}; size_t bi[3]={0,0,0}; size_t mk=16*M/N;
     for(int k=0;k<3;k++){ for(size_t i=imin;i<=M/2;i++){ int ok=1; for(int q=0;q<k;q++) if(i+mk>=bi[q]&&i<=bi[q]+mk) ok=0;
         if(!ok) continue; double s=cabs(z[i])/sw; if(s>best[k]){best[k]=s;bi[k]=i;} } }
     double c=0,sn=0; for(uint64_t n=lo+1;n<N;n++){ c+=f[n]*cos(2*M_PI*th0*(double)n); sn+=f[n]*sin(2*M_PI*th0*(double)n); }
     printf("win %d lo %llu sw %.6f peaks",w,(unsigned long long)lo,sw);
     for(int k=0;k<3;k++) printf(" %.8f:%.4f",(double)bi[k]/M,best[k]);
     printf(" at_th0 %.4f\n",sqrt(c*c+sn*sn)/sw); }
   free(z);}
  return 0; }
