// halfc.c — from a member dump: (a) counts on half-doublings (2^{h/2}, 2^{(h+1)/2}], h = 32..59 (complete bins only);
// (b) per octave j = 14..29: K, and the small summands a < 2L: every member n of the octave whose pair has a member a < 2L
// (a < n - a holds since n > 4L) — by r(n) = 1 that pair IS its unique pair; prints the number of DISTINCT such a
// (split a <= L: initial set; L < a < 2L: early) and the number of members born from one.
// usage: halfc dump.u32 L reached J   (J > 0: also the DISTINCT a < 2L over octaves J-4..J-3 (before) and J-2..J+2 (the stretch))
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
int main(int c,char**v){ FILE*f=fopen(v[1],"rb"); int L=atoi(v[2]); fseek(f,0,SEEK_END); long n=ftell(f)/4; rewind(f);
  uint32_t*M=malloc(n*4); if(fread(M,4,n,f)!=(size_t)n) return 2; fclose(f); uint64_t top=strtoull(v[3],0,10); int J=atoi(v[4]);
  uint64_t NB=(1ULL<<30)+2; uint8_t*bits=calloc(NB/8+1,1); for(long i=0;i<n;i++) bits[M[i]>>3]|=1<<(M[i]&7);
  #define ISM(x) ((bits[(x)>>3]>>((x)&7))&1)
  // reach: last complete point — runs that stopped have top < 2^30; treat bins with hi <= top as complete
  for(int h=32;h<60;h++){ double lo=pow(2,h/2.0), hi=pow(2,(h+1)/2.0); if(hi>top+1) break; long k=0;
    for(long i=0;i<n;i++) if(M[i]>lo && M[i]<=hi) k++; printf("half %d %.0f %.0f %ld %.6e\n",h,lo,hi,k,k/(hi-lo)); }
  long ne=0; while(ne<n && M[ne]<(uint32_t)(2*L)) ne++;
  char*used=calloc(ne,1); char*ub=calloc(ne,1); char*us=calloc(ne,1);
  for(int j=14;j<30;j++){ uint64_t lo=1ULL<<j, hi=2*lo; if(hi>top+1) break; long k=0,born=0; for(long e=0;e<ne;e++) used[e]=0;
    for(long i=0;i<n;i++){ uint64_t m=M[i]; if(m<=lo||m>hi) continue; k++;
      for(long e=0;e<ne;e++){ uint64_t a=M[e]; if(ISM(m-a)){ used[e]=1; if(J>0&&j>=J-4&&j<=J-3) ub[e]=1; if(J>0&&j>=J-2&&j<=J+2) us[e]=1; born++; break; } } }
    long dL=0,dE=0; for(long e=0;e<ne;e++) if(used[e]){ if(M[e]<=(uint32_t)L) dL++; else dE++; }
    printf("oct %d K %ld born_small %ld distinct_a_leL %ld distinct_a_L2L %ld early_set %ld\n",j,k,born,dL,dE,ne); }
  if(J>0){ long b0=0,b1=0,s0=0,s1=0; for(long e=0;e<ne;e++){ if(ub[e]){ if(M[e]<=(uint32_t)L) b0++; else b1++; } if(us[e]){ if(M[e]<=(uint32_t)L) s0++; else s1++; } }
    printf("union J %d before(J-4..J-3) distinct %ld (+%ld in (L,2L)) stretch(J-2..J+2) distinct %ld (+%ld)\n",J,b0,b1,s0,s1); }
  return 0; }
