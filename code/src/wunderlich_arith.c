/* arith.c -- Table I under different machine arithmetics (brute, n <= 5000, convention A: start k <= 100).
 * mode 0: IEEE double; 1: IEEE single (float, round to nearest); 2: IBM 360 short hex float emulated
 * (6 hex digits of fraction, every +,*,exp result CHOPPED toward zero; no guard digit modelled).
 * Usage: arith mode kind [args]  (kinds: const c | sqrt | inv | log p1 | lin a b) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int mode;
static double R(double x) {
  if (mode == 0 || x == 0) return x;
  if (mode == 1) return (double)(float)x;
  double a = fabs(x); int e = 0;               /* a = f * 16^e, f in [1/16, 1) */
  while (a >= 1) { a /= 16; e++; }
  while (a < 1.0 / 16) { a *= 16; e--; }
  double f = floor(a * 16777216.0) / 16777216.0; /* 24 bits = 6 hex digits, chopped */
  return copysign(ldexp(f, 4 * e), x);
}
int main(int argc, char **argv) {
  mode = atoi(argv[1]); const char *kind = argv[2]; double a0 = argc > 3 ? atof(argv[3]) : 0, a1 = argc > 4 ? atof(argv[4]) : 0;
  int N = 5000, M = 100; static double p[5001], s[5001];
  for (int k = 1; k <= M; k++) {
    double v = 0;
    if (!strcmp(kind, "const")) v = a0; else if (!strcmp(kind, "sqrt")) v = 1 / sqrt((double)k);
    else if (!strcmp(kind, "inv")) v = 1.0 / k; else if (!strcmp(kind, "log")) v = k == 1 ? a0 : 1 / log((double)k);
    else if (!strcmp(kind, "lin")) v = a0 + a1 * k;
    p[k] = R(v);
  }
  for (int n = M + 1; n <= N; n++) {
    int top = getenv("DIAG") ? n / 2 : (n - 1) / 2;   /* DIAG: sum to [n/2] (the k = n/2 square included) */
    double t = 0; for (int k = 1; k <= top; k++) t = R(t + R(p[k] * p[n - k]));
    s[n] = t; p[n] = R(t / R(exp(t)));
  }
  double S = 0; for (int k = 1; k <= N; k++) S = R(S + p[k]);
  double S2 = 0; for (int k = 1; k <= N; k++) S2 += p[k];
  printf("mode %d %s p(5000) %.9g s(5000) %.6f S %.4f (S summed exactly %.4f) p(101) %.5f p(200) %.5f\n", mode, kind, p[N], s[N], S, S2, p[101], p[200]);
  return 0;
}
