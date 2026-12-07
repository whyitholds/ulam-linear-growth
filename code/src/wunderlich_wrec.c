/* wrec.c -- Wunderlich 1971 recursion, written from his text (Computers in Number Theory, pp. 249-251):
 *   s(n) = sum_{k=1}^{[(n-1)/2]} p(k) p(n-k)        (1)
 *   p(n) = s(n) / e^{s(n)}                            (2)
 * with p(k) assigned for 1 <= k <= M (the start), the recursion for n > M.
 * Two engines: brute O(N^2) (-b) and an online divide-and-conquer FFT convolution (default).
 * Usage: wrec N M kind [args] [-b] [-v1] [-d dumpfile] [-x k:val]
 *   kinds: const c | sqrt | inv | log p1 | lin a b | ulam a b | rand K seed
 *   -v1 : sum to [n/2] instead of [(n-1)/2] (a variant, for Table I's discrimination only)
 *   -x k:val : override p(k)=val in the start (RED / variants)
 *   -d file : dump p(n), n in (N/2, N], float64, to file
 * Output: oct j sum (j=0: n in [1,2]; j>=1: n in (2^j, 2^{j+1}]), p/s/S at 5000, and p(n) for a few n.
 * Fence: an indicator start (ulam/rand) is built in memory only; nothing of it is printed. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>

typedef double complex cpx;
static double *p, *cc, *sv; static long N, M; static int variant = 0;

/* tabulated-twiddle FFT (twiddles computed by cexp per index: no recurrence drift) */
static cpx *tw = NULL; static long twn = 0;
static void prep_tw(long n) { if (n <= twn) return; free(tw); tw = malloc(sizeof(cpx) * (n / 2 + 1)); for (long k = 0; k <= n / 2; k++) tw[k] = cexp(2 * M_PI * I * (double)k / (double)n); twn = n; }
static void fft2(cpx *a, long n, int inv) {
  for (long i = 1, j = 0; i < n; i++) { long bit = n >> 1; for (; j & bit; bit >>= 1) j ^= bit; j ^= bit; if (i < j) { cpx t = a[i]; a[i] = a[j]; a[j] = t; } }
  for (long len = 2; len <= n; len <<= 1) {
    long h = len / 2, step = twn / len;
    for (long i = 0; i < n; i += len)
      for (long k = 0; k < h; k++) {
        cpx w = tw[k * step]; if (inv) w = conj(w);
        cpx u = a[i + k], v = a[i + k + h] * w; a[i + k] = u + v; a[i + k + h] = u - v;
      }
  }
  if (inv) for (long i = 0; i < n; i++) a[i] /= n;
}
static cpx *buf = NULL; static long bufn = 0;
/* out[t] += mult * sum_{i+j=t} a[i] b[j], for t in [t0, t1); a has length la (index offset oa), b length lb (offset 0) */
static void conv_add(const double *a, long la, long oa, const double *b, long lb, double mult, long t0, long t1) {
  long need = la + lb - 1, n = 1; while (n < need) n <<= 1;
  if (n > bufn) { free(buf); buf = malloc(sizeof(cpx) * n); bufn = n; }
  for (long i = 0; i < n; i++) buf[i] = (i < la ? a[i] : 0) + I * (i < lb ? b[i] : 0);
  fft2(buf, n, 0);
  /* A = (Z(k)+conj Z(-k))/2, B = (Z(k)-conj Z(-k))/(2i), C = A B = (Z(k)^2 - conj(Z(-k))^2)/(4i) */
  cpx *C = malloc(sizeof(cpx) * n);
  for (long k = 0; k < n; k++) { cpx z = buf[k], zm = conj(buf[(n - k) & (n - 1)]); C[k] = (z * z - zm * zm) / (4 * I); }
  fft2(C, n, 1);
  for (long t = t0; t < t1; t++) { long idx = t - oa; if (idx >= 0 && idx < need) cc[t] += mult * creal(C[idx]); }
  free(C);
}
static void finalize(long n, double cn) {
  if (n == 0) { p[0] = 0; return; }
  double s;
  if (variant == 0) s = (cn - ((n % 2 == 0) ? p[n / 2] * p[n / 2] : 0)) / 2;   /* k <= [(n-1)/2] */
  else s = (cn + ((n % 2 == 0) ? p[n / 2] * p[n / 2] : 0)) / 2;               /* k <= [n/2] */
  sv[n] = s;
  if (n > M) p[n] = s * exp(-s);
}
#define BASE 64
static void solve(long l, long r) {
  if (r - l <= BASE) {
    for (long n = l; n < r; n++) {
      double cn = cc[n];
      if (l == 0) { cn = 0; for (long i = 1; i < n; i++) cn += p[i] * p[n - i]; }
      else for (long i = l; i < n; i++) cn += 2 * p[i] * p[n - i];
      cc[n] = cn; finalize(n, cn);
    }
    return;
  }
  long mid = (l + r) / 2;
  solve(l, mid);
  if (l == 0) conv_add(p, mid, 0, p, mid, 1.0, mid, r);
  else conv_add(p + l, mid - l, l, p, r - l, 2.0, mid, r);
  solve(mid, r);
}
/* U(a,b): n > b is a member iff it has exactly one representation as a sum of two distinct earlier members */
static void ulam_ind(long a, long b, long lim, double *ind) {
  long *m = malloc(sizeof(long) * (lim + 2)); long cnt = 0; char *in = calloc(lim + 2, 1);
  m[cnt++] = a; m[cnt++] = b; in[a] = in[b] = 1;
  for (long n = b + 1; n <= lim; n++) {
    int r = 0; for (long i = 0; i < cnt && 2 * m[i] < n; i++) if (n - m[i] <= lim && in[n - m[i]]) r++;
    if (r == 1) { m[cnt++] = n; in[n] = 1; }
  }
  for (long n = 1; n <= lim; n++) ind[n] = in[n] ? 1.0 : 0.0;
  fprintf(stderr, "ulam %ld %ld: %ld members <= %ld (count only)\n", a, b, cnt, lim);
  free(m); free(in);
}
static unsigned long long sm_state;
static unsigned long long splitmix(void) { unsigned long long z = (sm_state += 0x9E3779B97F4A7C15ULL); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }

int main(int argc, char **argv) {
  if (argc < 4) { fprintf(stderr, "usage\n"); return 2; }
  N = atol(argv[1]); M = atol(argv[2]); const char *kind = argv[3];
  int brute = 0; const char *dump = NULL; int ai = 4; double args[3] = {0, 0, 0}; int na = 0;
  long xk[16]; double xv[16]; int nx = 0;
  for (; ai < argc; ai++) {
    if (!strcmp(argv[ai], "-b")) brute = 1;
    else if (!strcmp(argv[ai], "-v1")) variant = 1;
    else if (!strcmp(argv[ai], "-d")) dump = argv[++ai];
    else if (!strcmp(argv[ai], "-x")) { char *c = strchr(argv[++ai], ':'); xk[nx] = atol(argv[ai]); xv[nx++] = atof(c + 1); }
    else if (na < 3) args[na++] = atof(argv[ai]);
  }
  long L = 1; while (L < N) L <<= 1; if (L != N) { fprintf(stderr, "N must be a power of 2\n"); return 2; }
  p = calloc(N + 1, sizeof(double)); cc = calloc(N + 1, sizeof(double)); sv = calloc(N + 1, sizeof(double));
  double *st = calloc(M + 2, sizeof(double));
  if (!strcmp(kind, "const")) for (long k = 1; k <= M; k++) st[k] = args[0];
  else if (!strcmp(kind, "sqrt")) for (long k = 1; k <= M; k++) st[k] = 1 / sqrt((double)k);
  else if (!strcmp(kind, "inv")) for (long k = 1; k <= M; k++) st[k] = 1 / (double)k;
  else if (!strcmp(kind, "log")) { st[1] = args[0]; for (long k = 2; k <= M; k++) st[k] = 1 / log((double)k); }
  else if (!strcmp(kind, "lin")) for (long k = 1; k <= M; k++) st[k] = args[0] + args[1] * k;
  else if (!strcmp(kind, "ulam")) ulam_ind((long)args[0], (long)args[1], M, st);
  else if (!strcmp(kind, "rand")) {
    long K = (long)args[0]; sm_state = (unsigned long long)args[1];
    long *perm = malloc(sizeof(long) * M); for (long i = 0; i < M; i++) perm[i] = i + 1;
    for (long i = 0; i < K; i++) { long j = i + (long)(splitmix() % (unsigned long long)(M - i)); long t = perm[i]; perm[i] = perm[j]; perm[j] = t; }
    for (long i = 0; i < K; i++) st[perm[i]] = 1.0;
    free(perm);
  } else { fprintf(stderr, "unknown kind\n"); return 2; }
  for (int i = 0; i < nx; i++) st[xk[i]] = xv[i];
  for (long k = 1; k <= M && k <= N; k++) p[k] = st[k];
  double start_sum = 0; for (long k = 1; k <= M; k++) start_sum += st[k];
  if (brute) {
    for (long n = 1; n <= N; n++) {
      double s = 0; long top = variant ? n / 2 : (n - 1) / 2;
      for (long k = 1; k <= top; k++) s += p[k] * p[n - k];
      sv[n] = s; if (n > M) p[n] = s * exp(-s);
    }
  } else {
    prep_tw(N);
    solve(0, N);   /* n in [0, N) */
    double s = 0; for (long k = 1; k <= (N - 1) / 2; k++) s += p[k] * p[N - k];   /* n = N directly */
    if (variant) s += p[N / 2] * p[N / 2];
    sv[N] = s; if (N > M) p[N] = s * exp(-s);
  }
  printf("wrec N %ld M %ld kind %s args %g %g engine %s variant %d start_sum %.9f\n", N, M, kind, args[0], args[1], brute ? "brute" : "cdq", variant, start_sum);
  printf("oct 0 %.6f\n", p[1] + (N >= 2 ? p[2] : 0));
  for (int j = 1; (1L << (j + 1)) <= N; j++) { double t = 0; for (long n = (1L << j) + 1; n <= (1L << (j + 1)); n++) t += p[n]; printf("oct %d %.6f\n", j, t); }
  if (N >= 5000) { double S = 0; for (long k = 1; k <= 5000; k++) S += p[k]; printf("at5000 p %.10g s %.8f S %.6f\n", p[5000], sv[5000], S); }
  long probe[] = {101, 102, 200, 1000, 5000, 1L << 15, 1L << 20, 1L << 22, 0};
  for (int i = 0; probe[i]; i++) if (probe[i] <= N && probe[i] > M) printf("pn %ld %.12g s %.10g\n", probe[i], p[probe[i]], sv[probe[i]]);
  if (dump) { FILE *f = fopen(dump, "wb"); fwrite(p + N / 2 + 1, sizeof(double), N / 2, f); fclose(f); }
  return 0;
}
