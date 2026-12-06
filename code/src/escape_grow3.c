// grow3.c — grow.c's world mode (same basis draw, same rule), plus: a full member dump (uint32, ascending)
// and an optional RUN CUT of the basis (cut=1: within each maximal run of consecutive basis integers drop
// every fourth, i.e. the 4th, 8th, ... element of the run, so every run has length <= 3). No anatomy here.
// usage: grow3 L p seed capexp tlimit_s dumpfile cut
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
static uint64_t sm_state;
static uint64_t splitmix(void){uint64_t z=(sm_state+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
static double urand(void){return (splitmix()>>11)*(1.0/9007199254740992.0);}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static uint32_t *mem; static size_t nm=0, capm=0;
static void push_member(uint32_t x){if(nm==capm){capm=capm?2*capm:1<<16;mem=realloc(mem,capm*sizeof(uint32_t));if(!mem){perror("realloc");exit(2);}}mem[nm++]=x;}
static int octave_of(uint64_t n){ if(n<=2) return 0; return 63-__builtin_clzll(n-1); }
int main(int argc,char**argv){
  if(argc<8){fprintf(stderr,"usage: grow3 L p seed capexp tlimit dumpfile cut\n");return 1;}
  int L=atoi(argv[1]); double p=atof(argv[2]); sm_state=strtoull(argv[3],0,10); int ce=atoi(argv[4]); double tl=atof(argv[5]);
  const char*dumpf=argv[6]; int cut=atoi(argv[7]);
  uint64_t cap=1ULL<<ce; uint8_t*c=calloc(cap+2,1); if(!c){perror("calloc");return 2;}
  double t0=now();
  char*inb=calloc(L+2,1); for(int b=1;b<=L;b++) inb[b]=(p>=1.0)?1:(urand()<p);
  int ncut=0;
  if(cut){ int run=0; for(int b=1;b<=L;b++){ if(inb[b]){ run++; if(run%4==0){inb[b]=0;ncut++;} } else run=0; } }
  // note: after dropping the 4th element the run index continues (the 5th,6th,7th stay, the 8th drops)
  for(int b=1;b<=L;b++){ if(!inb[b]) continue;
    for(size_t i=0;i<nm;i++){ uint64_t t=(uint64_t)b+mem[i]; if(t>cap)break; uint8_t v=c[t]; c[t]=v+(v<2);}
    c[b]|=0x80; push_member(b); }
  size_t nbasis=nm; uint64_t reached=cap; int stopped=0;
  for(uint64_t n=(uint64_t)L+1;n<=cap;n++){
    if((n&0xFFFF)==0 && now()-t0>tl){ reached=n-1; stopped=1; break; }
    if((c[n]&0x7F)!=1) continue;
    for(size_t i=0;i<nm;i++){ uint64_t t=n+mem[i]; if(t>cap)break; uint8_t v=c[t]; c[t]=v+(v<2);}
    c[n]|=0x80; push_member((uint32_t)n);
  }
  double el=now()-t0; uint64_t full=1; while(full*2<=reached) full*=2;
  printf("world L %d p %g seed %s basis %zu reached %llu stopped %d secs %.1f members %zu cut %d ncut %d\n",L,p,argv[3],nbasis,(unsigned long long)reached,stopped,el,nm,cut,ncut);
  long long cnt[64]={0}; for(size_t i=0;i<nm;i++) cnt[octave_of(mem[i])]++;
  for(int j=0;j<63;j++){ uint64_t hi=1ULL<<(j+1); if(hi<=full) printf("oct %d %lld\n",j,cnt[j]); else if(cnt[j]) printf("partial %d %lld\n",j,cnt[j]); }
  if(stopped) printf("partial_upto %llu\n",(unsigned long long)reached);
  FILE*f=fopen(dumpf,"wb"); fwrite(mem,4,nm,f); fclose(f);
  return 0;
}
