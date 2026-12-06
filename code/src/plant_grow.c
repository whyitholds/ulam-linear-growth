// grow.c — clean-room generator for 'a random basis on [1,L], then the Ulam rule above L'.
// Rule: basis B = random subset of [1,L] (each integer independently with prob p; p>=1 -> all of [1,L]);
// every basis integer is a declared member; for n > L, n is a member iff EXACTLY ONE unordered pair of
// DISTINCT earlier members sums to n.
// Method: one byte per integer up to the cap; low bits = saturating pair count (0,1,2+), bit 7 = member flag.
// When a member m is accepted, for every earlier member a (ascending) with m+a <= cap: cnt[m+a]++ (saturating).
// Targets m+a > m are always undecided, so the member flag is never touched by an increment.
//
// usage: grow world L p seed capexp tlimit_s [dumpN dumpfile]
//        grow planted_det c capexp            (members n_k = ceil(k^2/c^2), k>=1: counting fn ~ c*sqrt(N))
//        grow planted_rnd c capexp seed       (each n in member with prob min(1, c/(2 sqrt n)))
// output: lines 'oct j count' = members in (2^j, 2^(j+1)] (j=0 line counts {1,2}), 'partial j count upto' for an
// incomplete top octave, then anatomy lines for the highest complete octave.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

static uint64_t sm_state;
static uint64_t splitmix(void){uint64_t z=(sm_state+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
static double urand(void){return (splitmix()>>11)*(1.0/9007199254740992.0);}
static int cmp32(const void*a,const void*b){uint32_t x=*(const uint32_t*)a,y=*(const uint32_t*)b;return x<y?-1:x>y;}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}

static uint32_t *mem; static size_t nm=0, capm=0;
static void push_member(uint32_t x){if(nm==capm){capm=capm?2*capm:1<<16;mem=realloc(mem,capm*sizeof(uint32_t));if(!mem){perror("realloc");exit(2);}}mem[nm++]=x;}
static int octave_of(uint64_t n){ /* n in (2^j, 2^(j+1)] -> j ; n=1 -> j=-1 counted into j=0 line */
  if(n<=2) return 0; int j=63-__builtin_clzll(n-1); return j; }

static void print_octaves(uint64_t upto){ /* complete octaves up to 'upto' (a power of two), partial above */
  long long cnt[64]={0}; for(size_t i=0;i<nm;i++) cnt[octave_of(mem[i])]++;
  for(int j=0;j<63;j++){ uint64_t hi=1ULL<<(j+1); if(hi<=upto) printf("oct %d %lld\n",j,cnt[j]); else { if(cnt[j]) printf("partial %d %lld\n",j,cnt[j]); } }
}

int main(int argc,char**argv){
  if(argc<2){fprintf(stderr,"usage\n");return 1;}
  if(!strcmp(argv[1],"planted_det")||!strcmp(argv[1],"planted_rnd")){
    double c=atof(argv[2]); int ce=atoi(argv[3]); uint64_t cap=1ULL<<ce;
    if(!strcmp(argv[1],"planted_det")){ for(uint64_t k=1;;k++){ uint64_t n=(uint64_t)ceil((double)k*k/(c*c)); if(n>cap)break; if(nm && n<=mem[nm-1]) continue; push_member((uint32_t)n);} }
    else { sm_state=strtoull(argv[4],0,10); for(uint64_t n=1;n<=cap;n++){ double q=c/(2*sqrt((double)n)); if(urand()<q) push_member((uint32_t)n);} }
    print_octaves(cap); printf("members %zu\n",nm); return 0;
  }
  // world
  int L=atoi(argv[2]); double p=atof(argv[3]); sm_state=strtoull(argv[4],0,10); int ce=atoi(argv[5]); double tl=atof(argv[6]);
  uint64_t dumpN=0; const char*dumpf=0; if(argc>8){dumpN=strtoull(argv[7],0,10); dumpf=argv[8];}
  uint64_t cap=1ULL<<ce; uint8_t*c=calloc(cap+2,1); if(!c){perror("calloc");return 2;}
  double t0=now();
  // basis
  double PA=getenv("PA")?atof(getenv("PA")):0, PS=getenv("PS")?atof(getenv("PS")):1, PT=getenv("PT")?atof(getenv("PT")):0;
  for(int b=1;b<=L;b++){ double u=urand(); double q=p*(1+PS*PA*cos(2*M_PI*PT*b)); int in = (q>=1.0) ? 1 : (u<q); if(!in) continue;
    for(size_t i=0;i<nm;i++){ uint64_t t=(uint64_t)b+mem[i]; if(t>cap)break; uint8_t v=c[t]; c[t]=v+(v<2);}
    c[b]|=0x80; push_member(b); }
  size_t nbasis=nm;
  uint64_t reached=cap; int stopped=0;
  for(uint64_t n=(uint64_t)L+1;n<=cap;n++){
    if((n&0xFFFF)==0 && now()-t0>tl){ reached=n-1; stopped=1; break; }
    if((c[n]&0x7F)!=1) continue;
    for(size_t i=0;i<nm;i++){ uint64_t t=n+mem[i]; if(t>cap)break; uint8_t v=c[t]; c[t]=v+(v<2);}
    c[n]|=0x80; push_member((uint32_t)n);
  }
  double el=now()-t0;
  uint64_t full=1; while(full*2<=reached) full*=2;
  printf("world L %d p %g seed %s basis %zu reached %llu stopped %d secs %.1f members %zu\n",L,p,argv[4],nbasis,(unsigned long long)reached,stopped,el,nm);
  print_octaves(full);
  if(stopped) printf("partial_upto %llu\n",(unsigned long long)reached);
  if(dumpf){ FILE*f=fopen(dumpf,"wb"); for(size_t i=0;i<nm && mem[i]<=dumpN;i++) fwrite(&mem[i],4,1,f); fclose(f); }
  // anatomy of the highest complete octave (full/2, full]
  uint64_t lo=full/2, hi=full; if(lo<(uint64_t)L) { printf("anatomy none\n"); return 0; }
  size_t i0=0; while(i0<nm && mem[i0]<=lo) i0++; size_t i1=i0; while(i1<nm && mem[i1]<=hi) i1++;
  size_t k=i1-i0; printf("anatomy_octave %llu %llu members %zu\n",(unsigned long long)lo,(unsigned long long)hi,k);
  if(k<2) return 0;
  // gaps
  double mean=(double)(mem[i1-1]-mem[i0])/(k-1); size_t small=0,big=0,leL=0; uint32_t gmax=0; double s2=0;
  uint32_t *g=malloc((k-1)*4); for(size_t i=i0+1;i<i1;i++){ uint32_t d=mem[i]-mem[i-1]; g[i-i0-1]=d; if(d<0.1*mean)small++; if(d>3*mean)big++; if(d<=(uint32_t)L)leL++; if(d>gmax)gmax=d; s2+=(d-mean)*(d-mean);}
  qsort(g,k-1,4,cmp32);
  printf("gaps mean %.1f median %u max %u cv %.3f share_lt_0.1mean %.4f share_gt_3mean %.4f share_le_L %.4f (exp: 0.095 0.050)\n",mean,g[(k-1)/2],gmax,sqrt(s2/(k-1))/mean,(double)small/(k-1),(double)big/(k-1),(double)leL/(k-1));
  // parents: sample up to 2000 members evenly; find the unique pair a<b, a+b=n, a,b members
  size_t S = k<2000?k:2000; size_t nb=0,nl=0,nbad=0; double sum_bfrac=0, sum_afrac_late=0; size_t a_le_L_b_prev=0;
  for(size_t s=0;s<S;s++){ size_t idx=i0+(size_t)((double)s*k/S); uint32_t n=mem[idx]; int found=0; uint32_t A=0,B=0;
    for(size_t i=0;i<nm && 2*(uint64_t)mem[i]<n;i++){ uint32_t a=mem[i]; if(c[n-a]&0x80){found++;A=a;B=n-a;} }
    if(found!=1){nbad++;continue;}
    if(A<=(uint32_t)L){ nb++; if(B==mem[idx-1]) a_le_L_b_prev++; } else { nl++; sum_afrac_late+=(double)A/n; }
    sum_bfrac+=(double)B/n; }
  printf("parents sampled %zu basis_parent %zu late_late %zu bad %zu share_basis %.4f mean_b_over_n %.4f basis_parent_with_b_prev_member %zu mean_a_over_n_latelate %.4f\n",S,nb,nl,nbad,(double)nb/(S-nbad>0?S-nbad:1),sum_bfrac/(S-nbad>0?S-nbad:1),a_le_L_b_prev,nl?sum_afrac_late/nl:0);
  // full pair counts r(n) at 4000 random integers of the octave (members excluded and included separately)
  { size_t T=4000; long long hist[8]={0}; double sr=0,sr2=0; size_t nmem=0; double srm=0;
    for(size_t s=0;s<T;s++){ uint64_t n=lo+1+(uint64_t)(urand()*(hi-lo)); long long r=0;
      for(size_t i=0;i<nm && 2*(uint64_t)mem[i]<n;i++){ if(c[n-mem[i]]&0x80) r++; }
      if(c[n]&0x80){nmem++; srm+=r; continue;}
      sr+=r; sr2+=(double)r*r; hist[r<7?r:7]++; }
    size_t T0=T-nmem; double mu=sr/T0, var=sr2/T0-mu*mu;
    printf("pairs_r nonmembers %zu mean %.3f var %.3f P0 %.4f P1 %.4f P2 %.4f P3 %.4f P4 %.4f P5 %.4f P6 %.4f P7+ %.4f | poisson P0 %.4f P1 %.4f\n",T0,mu,var,(double)hist[0]/T0,(double)hist[1]/T0,(double)hist[2]/T0,(double)hist[3]/T0,(double)hist[4]/T0,(double)hist[5]/T0,(double)hist[6]/T0,(double)hist[7]/T0,exp(-mu),mu*exp(-mu));
  }
  return 0;
}
