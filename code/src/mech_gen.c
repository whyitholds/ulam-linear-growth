// gen.c (mechanism) — a copy of src/cut_grow3.c (the run cut, data/growth_a3) with the cap exact (no time limit) and member lists dumped, its kill and gap reports left out. The exactly-1 rule (as grow.c) from a basis whose runs are cut.
// BASIS: r:L:p:k  = each of [1, L] with prob p (splitmix64 draw in order, as grow.c / grow2.c), then THE CUT:
//                   within each maximal run of consecutive basis integers drop every (k+1)-th integer
//                   (the run's (k+1)-th, 2(k+1)-th, ... element), so every run has length <= k. k = 0: no cut.
//        a:L:k    = all of [1, L], then the same cut (k = 0: no cut).
// usage: grow3 BASIS seed capexp tlimit
// prints: header (basis size, longest run), 'oct j count', then per complete octave above 2L:
//   'kill j nsampled nonmem nonmem_r>=2 runkilled'  — THE LEMMA's count on up to 20000 uniform integers:
//   n is RUN-KILLED if some maximal basis run R holds two distinct x, y with n-x and n-y members (two distinct
//   representations {x, n-x}, {y, n-y} through one run);
//   'gaps j members share_gap<=L median_gap median_silence(gaps>L) share_gap<=L/4'.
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
static int cmp32(const void*a,const void*b){uint32_t x=*(const uint32_t*)a,y=*(const uint32_t*)b;return x<y?-1:x>y;}
static uint32_t *mem; static size_t nm=0, capm=0;
static void push_member(uint32_t x){if(nm==capm){capm=capm?2*capm:1<<16;mem=realloc(mem,capm*sizeof(uint32_t));if(!mem){perror("realloc");exit(2);}}mem[nm++]=x;}
static int octave_of(uint64_t n){ if(n<=2) return 0; return 63-__builtin_clzll(n-1); }
int main(int argc,char**argv){
  if(argc<6){fprintf(stderr,"usage\n");return 1;}
  const char*bs=argv[1]; sm_state=strtoull(argv[2],0,10); int ce=atoi(argv[3]); double tl=atof(argv[4]);
  int L, k; double p=1; const char*pre=argv[5];
  if(bs[0]=='r'){ L=atoi(bs+2); const char*q=strchr(bs+2,':')+1; p=atof(q); k=atoi(strchr(q,':')+1); }
  else { L=atoi(bs+2); k=atoi(strchr(bs+2,':')+1); }
  uint8_t *inb=calloc(L+2,1);
  for(int b=1;b<=L;b++) inb[b]=(bs[0]!='r'||p>=1.0)?1:(urand()<p);
  uint8_t *raw=malloc(L+2); memcpy(raw,inb,L+2);
  size_t nraw=0; for(int b=1;b<=L;b++) nraw+=inb[b];
  if(k>0){ int pos=0; for(int b=1;b<=L;b++){ if(!inb[b]){pos=0;continue;} pos++; if(pos==k+1){ inb[b]=0; pos=0; } } }
  int longest=0, cur=0, nruns=0; for(int b=1;b<=L+1;b++){ if(b<=L&&inb[b]){cur++;} else { if(cur>0)nruns++; if(cur>longest)longest=cur; cur=0; } }
  // run id per basis integer
  int *runid=calloc(L+2,sizeof(int)); { int id=0; for(int b=1;b<=L;b++){ if(inb[b]){ if(b==1||!inb[b-1]) id++; runid[b]=id; } } }
  uint64_t cap=1ULL<<ce; uint8_t *c=calloc(cap+2,1); if(!c){perror("calloc");return 2;}
  double t0=now();
  for(int b=1;b<=L;b++){ if(!inb[b]) continue;
    for(size_t i=0;i<nm;i++){ uint64_t t=(uint64_t)b+mem[i]; if(t>cap)break; uint8_t v=c[t]; c[t]=v+(v<2);} c[b]|=0x80; push_member(b); }
  size_t nbasis=nm; uint64_t reached=cap; int stopped=0;
  for(uint64_t n=(uint64_t)L+1;n<=cap;n++){
    
    if((c[n]&0x7F)!=1) continue;
    for(size_t i=0;i<nm;i++){ uint64_t t=n+mem[i]; if(t>cap)break; uint8_t v=c[t]; c[t]=v+(v<2);} c[n]|=0x80; push_member((uint32_t)n); }
  char fn[512]; FILE*f;
  sprintf(fn,"%s.members",pre); f=fopen(fn,"wb"); fwrite(mem,4,nm,f); fclose(f);
  { size_t nb=0; uint32_t*t=malloc(4*(L+1)); for(int b=1;b<=L;b++) if(inb[b]) t[nb++]=b; sprintf(fn,"%s.basis",pre); f=fopen(fn,"wb"); fwrite(t,4,nb,f); fclose(f);
    nb=0; for(int b=1;b<=L;b++) if(raw[b]) t[nb++]=b; sprintf(fn,"%s.raw",pre); f=fopen(fn,"wb"); fwrite(t,4,nb,f); fclose(f); }
  printf("world basis %s seed %s L %d raw %zu cut_k %d nbasis %zu runs %d longest_run %d reached %llu members %zu\n",bs,argv[2],L,nraw,k,nbasis,nruns,longest,(unsigned long long)cap,nm);
  long long oc[64]={0}; for(size_t i=0;i<nm;i++) oc[octave_of(mem[i])]++;
  for(int j=0;j<63;j++) if((1ULL<<(j+1))<=cap) printf("oct %d %lld\n",j,oc[j]);
  return 0; }
