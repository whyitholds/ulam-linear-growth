/* nested_gen.c — the nested rule from the definition.
   Start 1,2. For n >= 3: n is a member iff r(n) = #{ {a,b} : a<b, a,b members < n, a+b=n }
   lies in [1, s]. Counts saturate at 255 (s <= 50 < 255, so membership is exact).
   usage: gen s N out.bin   (out.bin: N bytes, byte n = 1 iff n is a member; byte 0 = 0) */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int argc, char **argv) {
  int s = atoi(argv[1]); long N = atol(argv[2]);
  uint8_t *cnt = calloc(N, 1), *mem = calloc(N, 1);
  int32_t *A = malloc(sizeof(int32_t) * N); long k = 0;
  for (long n = 1; n < N; n++) {
    int in = (n <= 2) ? 1 : (cnt[n] >= 1 && cnt[n] <= s);
    if (!in) continue;
    mem[n] = 1;
    for (long i = 0; i < k; i++) {           /* pairs {A[i], n}, A[i] < n */
      long t = A[i] + n; if (t >= N) break;   /* A ascending */
      if (cnt[t] < 255) cnt[t]++;
    }
    A[k++] = n;
  }
  FILE *f = fopen(argv[3], "wb"); fwrite(mem, 1, N, f); fclose(f);
  fprintf(stderr, "s=%d N=%ld members=%ld\n", s, N, k);
  return 0;
}
