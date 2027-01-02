/* heights.c -- model_v2, stage T1: no directors, matchings summed exactly.  Heights h = n/2 on a periodic lattice of d = 1, 2 or 3
   dimensions and side L, weight prod over links exp(W[h][h']) / prod n, total fixed.  One move: two layers go from one tower to another. */
#include <math.h>
#include <stdint.h>
static uint64_t s;
static inline uint64_t nx(void) { uint64_t z = (s += 0x9E3779B97F4A7C15ULL); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
static int hop(int r, int k, int L) { int p = 1; for (int i = 0; i < k / 2; i++) p *= L; int x = r / p % L; return r + p * (((k & 1 ? x + L - 1 : x + 1) % L) - x); }
int heights(int d, int L, int H, const double *W, int *h, long therm, int nmeas, int every, uint64_t seed, int *out) {
  int N = 1; for (int i = 0; i < d; i++) N *= L;
  s = seed * 7919;
  for (long sw = -therm; sw < (long)nmeas * every; sw++) {
    for (int t = 0; t < N; t++) {
      int a = nx() % N, b = (nx() >> 20) & 1 ? (int)(nx() % N) : hop(a, (nx() >> 20) % (2 * d), L);   /* each step is as likely as its reverse */
      if (a == b || h[a] < 2 || h[b] > H - 2) continue;
      double e = 0;
      for (int k = 0; k < 2; k++) { int r = k ? b : a, c = h[r], q = k ? c + 1 : c - 1;
        for (int i = 0; i < 2 * d; i++) { int y = h[hop(r, i, L)]; e += W[q*H + y] - W[c*H + y]; }
        e -= log((double)q / c); h[r] = q; }
      if ((nx() >> 11) * 0x1.0p-53 >= exp(e)) { h[a]++; h[b]--; }
    }
    if (sw >= 0 && (sw + 1) % every == 0) for (int r = 0; r < N; r++) out[((sw + 1) / every - 1) * N + r] = 2 * h[r];
  }
  return 0;
}
