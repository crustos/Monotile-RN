/* layers.c -- model_v1, stage S10: columns with a fluctuating number of layers.
   Each column is a ring in time.  Neighbouring columns are joined by a matching that keeps the order in time.
   Called from m1_layers.py through ctypes. */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static uint64_t s[4];
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t nx(void) { uint64_t r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17; s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45); return r; }
static inline double U(void) { return (nx() >> 11) * 0x1.0p-53; }
static inline int R(int n) { return (int)(((nx() >> 32) * (uint64_t)n) >> 32); }

static int *up, *dn, *rt, *lf, *col, *sp, *cl, *list, *at, *fre, nfree, V;
static int *n;                                   /* layers of each column */
static int newc(void) { int c = fre[--nfree]; at[c] = V; list[V++] = c; return c; }
static void del(int c) { int e = list[--V]; list[at[c]] = e; at[e] = at[c]; fre[nfree++] = c; }

/* rods of the column to the right that c could be matched to: opposite colour, free on the left, between the matches around c */
static int gap(int c, int y, int *first, int *out, int cap) {
  int a = dn[c], b = up[c], g = 0, lo, hi;
  while (a != c && rt[a] < 0) a = dn[a];
  if (a == c) { lo = hi = -1; }
  else { while (rt[b] < 0) b = up[b]; lo = rt[a]; hi = rt[b]; }
  int i, e;
  if (lo < 0) { i = first[y]; e = i; do { if (lf[i] < 0 && cl[i] != cl[c]) { if (g < cap) out[g] = i; g++; } i = up[i]; } while (i != e); }
  else for (i = up[lo]; i != hi; i = up[i]) if (cl[i] != cl[c]) { if (g < cap) out[g] = i; g++; }
  return g;
}

/* N columns, n0 layers at the start, d states; M, B: N tables d*d (in time; to the next column, times f); lz: log weight of a rod of each column;
   uM, uB: violated bonds.  open: no joint between the last column and the first.  out: one row per measurement:
   V, n_x (N), matches (N), violated bonds of each column (N), m (sum of colour * O), m with the lowest wave in x (2) */
int run(int N, int n0, int d, const double *M, const double *B, const double *lz, const double *uM, const double *uB, const double *O,
        double alpha, int therm, int nmeas, int every, int open, uint64_t seed, double *out, int *nmax) {
  int cap = 4 * N * n0 + 64;
  uint64_t z = seed * 0x9E3779B97F4A7C15ULL + 12345;
  for (int i = 0; i < 4; i++) { z += 0x9E3779B97F4A7C15ULL; uint64_t t = z; t = (t ^ (t >> 30)) * 0xBF58476D1CE4E5B9ULL; t = (t ^ (t >> 27)) * 0x94D049BB133111EBULL; s[i] = t ^ (t >> 31); }
  int **P[] = {&up, &dn, &rt, &lf, &col, &sp, &cl, &list, &at, &fre};
  for (int i = 0; i < 10; i++) *P[i] = malloc(cap * sizeof(int));
  n = malloc(N * sizeof(int));
  int *first = malloc(N * sizeof(int)), *buf = malloc(cap * sizeof(int));
  double *M2 = malloc(N * d * d * sizeof(double)), *M3 = malloc(N * d * d * sizeof(double));
  for (int x = 0; x < N; x++) for (int a = 0; a < d; a++) for (int b = 0; b < d; b++) { double t = 0; for (int c = 0; c < d; c++) t += M[x*d*d + a*d + c] * M[x*d*d + c*d + b]; M2[x*d*d + a*d + b] = t; }
  for (int x = 0; x < N; x++) for (int a = 0; a < d; a++) for (int b = 0; b < d; b++) { double t = 0; for (int c = 0; c < d; c++) t += M[x*d*d + a*d + c] * M2[x*d*d + c*d + b]; M3[x*d*d + a*d + b] = t; }
  nfree = 0; V = 0;
  for (int i = cap - 1; i >= 0; i--) fre[nfree++] = i;
  for (int x = 0; x < N; x++) {
    int f = -1, p = -1;
    for (int k = 0; k < n0; k++) {
      int c = newc(); col[c] = x; cl[c] = (x + k) & 1; sp[c] = R(d); rt[c] = lf[c] = -1;
      if (p < 0) f = c; else { up[p] = c; dn[c] = p; }
      p = c;
    }
    up[p] = f; dn[f] = p; first[x] = f; n[x] = n0;
  }
  for (int x = 0; x < N; x++) { if (open && x == N - 1) break; int y = (x + 1) % N, a = first[x], b = first[y]; for (int k = 0; k < n0; k++) { rt[a] = b; lf[b] = a; a = up[a]; b = up[b]; } }
  double V0 = (double)N * n0, mu = 0;
  for (int x = 0; x < N; x++) mu -= lz[x] / N;
  int row = 3 * N + 4, over = 0;
  for (int sw = -therm; sw < nmeas * every; sw++) {
    long steps = N * (long)n0;
    for (long t = 0; t < steps; t++) {
      /* one director */
      { int c = list[R(V)], x = col[c]; const double *m = M + x*d*d; double w[9], tot = 0;
        const double *br = rt[c] >= 0 ? B + x*d*d : 0, *bl = lf[c] >= 0 ? B + ((x + N - 1) % N)*d*d : 0;
        int a = sp[dn[c]], b = sp[up[c]];
        for (int q = 0; q < d; q++) { double v = m[a*d + q] * m[q*d + b]; if (br) v *= br[q*d + sp[rt[c]]]; if (bl) v *= bl[sp[lf[c]]*d + q]; tot += v; w[q] = tot; }
        double r = U() * tot; int q = 0; while (q < d - 1 && w[q] < r) q++; sp[c] = q; }
      /* two layers put in or taken out */
      if (nx() >> 63) {
        int c = list[R(V)], x = col[c], e = up[c]; const double *m = M + x*d*d;
        double dv = V - V0, lw = 2 * (lz[x] + mu) - alpha * ((dv + 2) * (dv + 2) - dv * dv);
        if (V + 2 < cap && U() < exp(lw) * M3[x*d*d + sp[c]*d + sp[e]] / m[sp[c]*d + sp[e]] * V / (V + 2.)) {
          double tot = 0, w[9], r; int a, b, q;
          for (q = 0; q < d; q++) { tot += m[sp[c]*d + q] * M2[x*d*d + q*d + sp[e]]; w[q] = tot; }
          r = U() * tot; for (q = 0; q < d - 1 && w[q] < r; q++); int sa = q;
          for (tot = 0, q = 0; q < d; q++) { tot += m[sa*d + q] * m[q*d + sp[e]]; w[q] = tot; }
          r = U() * tot; for (q = 0; q < d - 1 && w[q] < r; q++); int sb = q;
          a = newc(); b = newc(); sp[a] = sa; sp[b] = sb; col[a] = col[b] = x; cl[a] = !cl[c]; cl[b] = cl[c]; rt[a] = lf[a] = rt[b] = lf[b] = -1;
          up[c] = a; dn[a] = c; up[a] = b; dn[b] = a; up[b] = e; dn[e] = b; n[x] += 2;
        }
      } else {
        int a = list[R(V)], b = up[a], x = col[a];
        if (n[x] > 2 && rt[a] < 0 && lf[a] < 0 && rt[b] < 0 && lf[b] < 0) {
          int c = dn[a], e = up[b]; const double *m = M + x*d*d; double dv = V - V0, lw = -2 * (lz[x] + mu) - alpha * ((dv - 2) * (dv - 2) - dv * dv);
          if (U() < exp(lw) * m[sp[c]*d + sp[e]] / M3[x*d*d + sp[c]*d + sp[e]] * V / (V - 2.)) {
            up[c] = e; dn[e] = c; if (first[x] == a || first[x] == b) first[x] = e; n[x] -= 2; del(a); del(b);
          }
        }
      }
      /* a match made or undone, twice */
      for (int k = 0; k < 2; k++) {
        int c = list[R(V)], x = col[c]; if (open && x == N - 1) continue;
        int y = (x + 1) % N;
        if (rt[c] >= 0) {
          int e = rt[c]; rt[c] = -1; lf[e] = -1; int g = gap(c, y, first, buf, cap);
          if (!(U() < 1 / (B[x*d*d + sp[c]*d + sp[e]] * g))) { rt[c] = e; lf[e] = c; }
        } else {
          int g = gap(c, y, first, buf, cap); if (!g) continue;
          int e = buf[R(g)]; if (U() < B[x*d*d + sp[c]*d + sp[e]] * g) { rt[c] = e; lf[e] = c; }
        }
      }
    }
    if (sw < -therm / 10) mu += 2 * alpha * (V0 - V) * .2;
    if (sw >= 0 && (sw + 1) % every == 0) {
      double *o = out + (long)((sw + 1) / every - 1) * row; memset(o, 0, row * sizeof(double)); o[0] = V;
      for (int x = 0; x < N; x++) o[1 + x] = n[x];
      for (int i = 0; i < V; i++) {
        int c = list[i], x = col[c]; double v = (cl[c] ? 1 : -1) * O[sp[c]];
        o[1 + 2*N + x] += uM[sp[c]*d + sp[up[c]]];
        if (rt[c] >= 0) { o[1 + N + x]++; double u = uB[sp[c]*d + sp[rt[c]]]; o[1 + 2*N + x] += u / 2; o[1 + 2*N + (x + 1) % N] += u / 2; }
        o[1 + 3*N] += v; o[2 + 3*N] += v * cos(2 * M_PI * x / N); o[3 + 3*N] += v * sin(2 * M_PI * x / N);
      }
    }
  }
  *nmax = over;
  for (int i = 0; i < 10; i++) free(*P[i]);
  free(n); free(first); free(buf); free(M2); free(M3);
  return 0;
}
