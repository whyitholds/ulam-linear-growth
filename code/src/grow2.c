// grow2.c — the EXACTLY-s rule from a basis, with the A2 reads.
// Rule: basis B (declared members); for n > L (L = the basis's upper bound), n is a member iff the number of
// unordered pairs {a, b}, a != b, of earlier members with a + b = n is EXACTLY s. s = 0: n > L is a member iff
// NO such pair exists. Same method as grow.c (byte per integer, low 7 bits = pair count saturating at 6,
// bit 7 = member flag). For s = 1 and the same basis it is grow.c (gated byte-for-byte on the octave counts).
// BASIS: k:K = {1..K} (L = K) ; a:L = all of [1, L] ; r:L:p = each of [1, L] with prob p (splitmix64, seed;
// the same draw order as grow.c).
// usage: grow2 s BASIS seed capexp tlimit [dumpfile]
// prints: header; 'oct j count'; for each complete octave above L the line 'rep ...' (see below);
// dumpfile (optional): the LATE members of the window (2^(J-1), 2^J], J = min(top complete, 24), uint32.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
static uint64_t sm_state;
static uint64_t splitmix(void){uint64_t z=(sm_state+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
static double urand(void){return (splitmix()>>11)*(1.0/9007199254740992.0);}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static uint32_t *mem; static size_t nm=0, capm=0;
static void push_member(uint32_t x){if(nm==capm){capm=capm?2*capm:1<<16;mem=realloc(mem,capm*sizeof(uint32_t));if(!mem){perror("realloc");exit(2);}}mem[nm++]=x;}
static int octave_of(uint64_t n){ if(n<=2) return 0; return 63-__builtin_clzll(n-1); }
// ---- smoothed density of LATE members (the world's own densities, for the independence model) ----
// bins: k <= 64 width 1; octave (2^j, 2^(j+1)], j >= 6: 64 bins of width 2^(j-6).
static int L; static uint8_t *c; static double *rho_bin; static int nbins;
static int bin_of(uint64_t k){ if(k<=64) return (int)k; int j=octave_of(k); uint64_t w=1ULL<<(j-6); return 65+(j-6)*64+(int)((k-(1ULL<<j)-1)/w); }
static void bin_range(int b,uint64_t*lo,uint64_t*hi){ if(b<=64){*lo=*hi=b;return;} int j=6+(b-65)/64, i=(b-65)%64; uint64_t w=1ULL<<(j-6); *lo=(1ULL<<j)+1+(uint64_t)i*w; *hi=*lo+w-1; }
static double rho(uint64_t k){ if(k==0) return 0; if(k<=(uint64_t)L) return (c[k]&0x80)?1.0:0.0; return rho_bin[bin_of(k)]; }
static double model_E(uint64_t n){ // sum over unordered pairs k < n-k of rho(k) rho(n-k)
  double e=0; for(size_t i=0;i<nm && mem[i]<=(uint32_t)L;i++){ uint64_t b=mem[i]; if(2*b>=n) break; e+=rho(n-b); }
  uint64_t kmax=(n-1)/2; if(kmax<=(uint64_t)L) return e;
  for(int b=bin_of(L+1);;b++){ uint64_t lo,hi; bin_range(b,&lo,&hi); if(lo>kmax) break; if(lo<(uint64_t)L+1) lo=L+1; if(hi>kmax) hi=kmax; if(hi<lo) continue;
    double len=(double)(hi-lo+1); double mid=0.5*(lo+hi); e+=len*rho_bin[b]*rho((uint64_t)llround(n-mid)); }
  return e; }
int main(int argc,char**argv){
  if(argc<6){fprintf(stderr,"usage\n");return 1;}
  int S=atoi(argv[1]); const char*bs=argv[2]; sm_state=strtoull(argv[3],0,10); int ce=atoi(argv[4]); double tl=atof(argv[5]);
  const char*dumpf=argc>6?argv[6]:0;
  int K=0; double p=1; if(bs[0]=='k'){K=atoi(bs+2);L=K;} else if(bs[0]=='a'){L=atoi(bs+2);} else if(bs[0]=='r'){L=atoi(bs+2); p=atof(strchr(bs+2,':')+1);} else return 1;
  uint64_t cap=1ULL<<ce; c=calloc(cap+2,1); if(!c){perror("calloc");return 2;}
  double t0=now();
  for(int b=1;b<=L;b++){ int in = (bs[0]!='r' || p>=1.0) ? 1 : (urand()<p); if(!in) continue;
    for(size_t i=0;i<nm;i++){ uint64_t t=(uint64_t)b+mem[i]; if(t>cap)break; uint8_t v=c[t]; c[t]=v+(v<6);} c[b]|=0x80; push_member(b); }
  size_t nbasis=nm; uint64_t reached=cap; int stopped=0;
  for(uint64_t n=(uint64_t)L+1;n<=cap;n++){
    if((n&0xFFFF)==0 && now()-t0>tl){ reached=n-1; stopped=1; break; }
    if((c[n]&0x7F)!=S) continue;
    for(size_t i=0;i<nm;i++){ uint64_t t=n+mem[i]; if(t>cap)break; uint8_t v=c[t]; c[t]=v+(v<6);} c[n]|=0x80; push_member((uint32_t)n); }
  double el=now()-t0; uint64_t full=1; while(full*2<=reached) full*=2;
  printf("world s %d basis %s seed %s L %d nbasis %zu reached %llu stopped %d secs %.1f members %zu\n",S,bs,argv[3],L,nbasis,(unsigned long long)reached,stopped,el,nm);
  long long oc[64]={0}; for(size_t i=0;i<nm;i++) oc[octave_of(mem[i])]++;
  for(int j=0;j<63;j++){ if((1ULL<<(j+1))<=full) printf("oct %d %lld\n",j,oc[j]); }
  if(stopped) printf("partial_upto %llu\n",(unsigned long long)reached);
  // bins of late density up to 'full'
  nbins=bin_of(full)+2; rho_bin=calloc(nbins,sizeof(double));
  { double *cnt=calloc(nbins,sizeof(double)), *wid=calloc(nbins,sizeof(double));
    for(int b=1;b<nbins;b++){ uint64_t lo,hi; bin_range(b,&lo,&hi); if(hi>full) hi=full; if(lo<(uint64_t)L+1) lo=L+1; wid[b]=hi>=lo?(double)(hi-lo+1):0; }
    for(size_t i=0;i<nm;i++) if(mem[i]>(uint32_t)L && mem[i]<=full) cnt[bin_of(mem[i])]+=1;
    for(int b=1;b<nbins;b++) rho_bin[b]=wid[b]>0?cnt[b]/wid[b]:0; free(cnt); free(wid); }
  // per complete octave above L: random integers (split by membership) and random members
  // rep j | ints: n_int meanR meanRLL meanE | nonmembers: n meanR meanRLL meanE | members(sampled): n meanR meanRLL meanE shareAllLL sharePairsLL
  int KS=300;
  for(int j=0;j<63;j++){ uint64_t lo=1ULL<<j, hi=1ULL<<(j+1); if(hi>full) break; if(lo<(uint64_t)L || j<4) continue;
    double sI[4]={0},sN[4]={0},sM[6]={0}; long nI=0,nN=0,nMs=0;
    for(int t=0;t<KS;t++){ uint64_t n=lo+1+(uint64_t)(urand()*(hi-lo)); long r=0,rl=0;
      for(size_t i=0;i<nm && 2*(uint64_t)mem[i]<n;i++){ if(c[n-mem[i]]&0x80){ r++; if(mem[i]>(uint32_t)L) rl++; } }
      double e=model_E(n); nI++; sI[0]+=r; sI[1]+=rl; sI[2]+=e;
      if(!(c[n]&0x80)){ nN++; sN[0]+=r; sN[1]+=rl; sN[2]+=e; } }
    size_t i0=0; while(i0<nm && mem[i0]<=lo) i0++; size_t i1=i0; while(i1<nm && mem[i1]<=hi) i1++; size_t k=i1-i0;
    size_t T=k<(size_t)KS?k:(size_t)KS;
    for(size_t t=0;t<T;t++){ uint32_t n=mem[i0+(size_t)((double)t*k/T)]; long r=0,rl=0;
      for(size_t i=0;i<nm && 2*(uint64_t)mem[i]<n;i++){ if(c[n-mem[i]]&0x80){ r++; if(mem[i]>(uint32_t)L) rl++; } }
      double e=model_E(n); nMs++; sM[0]+=r; sM[1]+=rl; sM[2]+=e; if(r>0 && rl==r) sM[3]+=1; sM[4]+=rl; sM[5]+=r; }
    printf("rep %d ints %ld %.4g %.4g %.4g non %ld %.4g %.4g %.4g mem %ld %.4g %.4g %.4g allLL %.4f pairsLL %.4f\n",j,
      nI,sI[0]/nI,sI[1]/nI,sI[2]/nI, nN,nN?sN[0]/nN:NAN,nN?sN[1]/nN:NAN,nN?sN[2]/nN:NAN,
      nMs,nMs?sM[0]/nMs:NAN,nMs?sM[1]/nMs:NAN,nMs?sM[2]/nMs:NAN,nMs?sM[3]/nMs:NAN,sM[5]>0?sM[4]/sM[5]:NAN); }
  if(dumpf){ int J=0; while((1ULL<<(J+1))<=full) J++; if(J>24) J=24; uint64_t lo=1ULL<<(J-1), hi=1ULL<<J;
    FILE*f=fopen(dumpf,"wb"); size_t w=0; for(size_t i=0;i<nm;i++) if(mem[i]>lo && mem[i]<=hi && mem[i]>(uint32_t)L){fwrite(&mem[i],4,1,f);w++;}
    fclose(f); printf("window %llu %llu late_members %zu\n",(unsigned long long)lo,(unsigned long long)hi,w); }
  return 0; }
