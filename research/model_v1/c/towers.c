/* towers.c -- model_v1, stage S11: towers of cubes over a plane, each with its own number of layers.
   Like layers.c, with two directions of space.  Called from m1_towers.py through ctypes. */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static uint64_t s[4];
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t nx(void) { uint64_t r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17; s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45); return r; }
static inline double U(void) { return (nx() >> 11) * 0x1.0p-53; }
static inline int R(int n) { return (int)(((nx() >> 32) * (uint64_t)n) >> 32); }

enum { D = 3 };
typedef struct { int up, dn, l[4], at; short col; signed char sp, cl; } cube;      /* l: +x, -x, +y, -y */
static cube *q;
static int *list, *fre, nfree, V, *n, *first;

static int gap(int c, int d, int y, int *out) {
  int a = q[c].dn, b = q[c].up, e = d ^ 1, g = 0;
  while (a != c && q[a].l[d] < 0) a = q[a].dn;
  if (a == c) { int i = first[y], z = i; do { if (q[i].l[e] < 0 && q[i].cl != q[c].cl) out[g++] = i; i = q[i].up; } while (i != z); return g; }
  while (q[b].l[d] < 0) b = q[b].up;
  for (int i = q[q[a].l[d]].up, hi = q[b].l[d]; i != hi; i = q[i].up) if (q[i].cl != q[c].cl) out[g++] = i;
  return g;
}

/* after c and e have been matched in direction d: does every walk of four steps around a vertical edge that uses this match return? */
static int closes(int c, int d) {
  for (int side = 0; side < 2; side++) {
    int p = ((d >> 1) ^ 1) * 2 + side, dir[4] = {d, p, d ^ 1, p ^ 1};
    for (int k = 0; k < 4; k++) {                                         /* k steps before this match */
      int a = c, b, ok = 1;
      for (int i = 0; i < k && ok; i++) { a = q[a].l[dir[(7 - i) & 3] ^ 1]; if (a < 0) ok = 0; }
      if (!ok) break;
      b = c;
      for (int i = 0; i < 4 - k && ok; i++) { b = q[b].l[dir[i]]; if (b < 0) ok = 0; }
      if (ok && a != b) return 0;
    }
  }
  return 1;
}

/* M: a 3x3 table in time for each tower; B: for each tower two tables, to +x and to +y.  open: 1 no joint across the end in x, 2 in y, 3 both; 4 added: walks around an edge must close.
   out: one row for each measurement: V, violated bonds, matches in x, in y, M_x, M_y, M_t, closed walks around an edge, walks begun, then n of every tower.
   usite: violated bonds of each tower, summed over measurements. */
int run(int X, int Y, int n0, const double *M, const double *B, double alpha, int therm, int nmeas, int every, int open, uint64_t seed, double *out, double *usite) {
  int T = X * Y, cap = 4 * T * n0 + 64;
  uint64_t z = seed * 0x9E3779B97F4A7C15ULL + 977;
  for (int i = 0; i < 4; i++) { z += 0x9E3779B97F4A7C15ULL; uint64_t t = z; t = (t ^ (t >> 30)) * 0xBF58476D1CE4E5B9ULL; t = (t ^ (t >> 27)) * 0x94D049BB133111EBULL; s[i] = t ^ (t >> 31); }
  q = malloc(cap * sizeof(cube)); list = malloc(cap * sizeof(int)); fre = malloc(cap * sizeof(int)); n = malloc(T * sizeof(int)); first = malloc(T * sizeof(int));
  int *buf = malloc(cap * sizeof(int)), *nb = malloc(4 * T * sizeof(int));
  double *M2 = malloc(T * 9 * sizeof(double)), *M3 = malloc(T * 9 * sizeof(double));
  for (int t = 0; t < T; t++) {
    int x = t % X, y = t / X;
    nb[4*t] = (x + 1) % X + X * y; nb[4*t + 1] = (x + X - 1) % X + X * y; nb[4*t + 2] = x + X * ((y + 1) % Y); nb[4*t + 3] = x + X * ((y + Y - 1) % Y);
    if (open & 1) { if (x == X - 1) nb[4*t] = -1; if (x == 0) nb[4*t + 1] = -1; }
    if (open & 2) { if (y == Y - 1) nb[4*t + 2] = -1; if (y == 0) nb[4*t + 3] = -1; }
    for (int a = 0; a < D; a++) for (int b = 0; b < D; b++) { double v = 0; for (int c = 0; c < D; c++) v += M[t*9 + a*3 + c] * M[t*9 + c*3 + b]; M2[t*9 + a*3 + b] = v; }
    for (int a = 0; a < D; a++) for (int b = 0; b < D; b++) { double v = 0; for (int c = 0; c < D; c++) v += M[t*9 + a*3 + c] * M2[t*9 + c*3 + b]; M3[t*9 + a*3 + b] = v; }
  }
  nfree = 0; V = 0; for (int i = cap - 1; i >= 0; i--) fre[nfree++] = i;
  for (int t = 0; t < T; t++) {
    int p = -1;
    for (int k = 0; k < n0; k++) { int c = fre[--nfree]; q[c].at = V; list[V++] = c; q[c].col = t; q[c].cl = (t % X + t / X + k) & 1; q[c].sp = R(D); for (int d = 0; d < 4; d++) q[c].l[d] = -1; if (p < 0) first[t] = c; else { q[p].up = c; q[c].dn = p; } p = c; }
    q[p].up = first[t]; q[first[t]].dn = p; n[t] = n0;
  }
  for (int t = 0; t < T; t++) for (int d = 0; d < 4; d += 2) if (nb[4*t + d] >= 0) { int a = first[t], b = first[nb[4*t + d]]; for (int k = 0; k < n0; k++) { q[a].l[d] = b; q[b].l[d + 1] = a; a = q[a].up; b = q[b].up; } }
  double V0 = (double)T * n0, mu = 0;
  int row = 9 + T;
  for (int sw = -therm; sw < nmeas * every; sw++) {
    for (long t = 0; t < (long)V0; t++) {
      for (int rep = 0; rep < 2; rep++) {                                   /* a director */
        cube *c = q + list[R(V)]; int x = c->col; const double *m = M + 9*x; double w[3], tot = 0; int a = q[c->dn].sp, b = q[c->up].sp;
        for (int k = 0; k < D; k++) {
          double v = m[a*3 + k] * m[k*3 + b];
          for (int d = 0; d < 4; d++) if (c->l[d] >= 0) v *= B[18 * ((d & 1) ? q[c->l[d]].col : x) + 9 * (d >> 1) + 3*k + q[c->l[d]].sp];      /* symmetric tables */
          tot += v; w[k] = tot;
        }
        double r = U() * tot; int k = 0; while (k < D - 1 && w[k] < r) k++; c->sp = k;
      }
      for (int rep = 0; rep < 2; rep++) if (nx() >> 63) {                   /* two cubes put in */
        int c = list[R(V)], x = q[c].col, e = q[c].up; const double *m = M + 9*x; double dv = V - V0, lw = 2 * mu - alpha * ((dv + 2) * (dv + 2) - dv * dv);
        int sc = q[c].sp, se = q[e].sp;
        if (V + 2 < cap && U() < exp(lw) * M3[9*x + 3*sc + se] / m[3*sc + se] * V / (V + 2.)) {
          double w[3], tot = 0, r; int k, a, b, sa, sb;
          for (k = 0; k < D; k++) { tot += m[3*sc + k] * M2[9*x + 3*k + se]; w[k] = tot; }
          r = U() * tot; for (k = 0; k < D - 1 && w[k] < r; k++); sa = k;
          for (tot = 0, k = 0; k < D; k++) { tot += m[3*sa + k] * m[3*k + se]; w[k] = tot; }
          r = U() * tot; for (k = 0; k < D - 1 && w[k] < r; k++); sb = k;
          a = fre[--nfree]; q[a].at = V; list[V++] = a; b = fre[--nfree]; q[b].at = V; list[V++] = b;
          q[a].sp = sa; q[b].sp = sb; q[a].col = q[b].col = x; q[a].cl = !q[c].cl; q[b].cl = q[c].cl; for (int d = 0; d < 4; d++) q[a].l[d] = q[b].l[d] = -1;
          q[c].up = a; q[a].dn = c; q[a].up = b; q[b].dn = a; q[b].up = e; q[e].dn = b; n[x] += 2;
        }
      } else {                                                              /* two cubes taken out */
        int a = list[R(V)], b = q[a].up, x = q[a].col;
        if (n[x] > 2 && (q[a].l[0] & q[a].l[1] & q[a].l[2] & q[a].l[3] & q[b].l[0] & q[b].l[1] & q[b].l[2] & q[b].l[3]) < 0
            && q[a].l[0] < 0 && q[a].l[1] < 0 && q[a].l[2] < 0 && q[a].l[3] < 0 && q[b].l[0] < 0 && q[b].l[1] < 0 && q[b].l[2] < 0 && q[b].l[3] < 0) {
          int c = q[a].dn, e = q[b].up, sc = q[c].sp, se = q[e].sp; const double *m = M + 9*x; double dv = V - V0, lw = -2 * mu - alpha * ((dv - 2) * (dv - 2) - dv * dv);
          if (U() < exp(lw) * m[3*sc + se] / M3[9*x + 3*sc + se] * V / (V - 2.)) {
            q[c].up = e; q[e].dn = c; if (first[x] == a || first[x] == b) first[x] = e; n[x] -= 2;
            for (int k = 0; k < 2; k++) { int o = k ? b : a, l = list[--V]; list[q[o].at] = l; q[l].at = q[o].at; fre[nfree++] = o; }
          }
        }
      }
      for (int rep = 0; rep < 4; rep++) {                                   /* a match made or undone */
        int c = list[R(V)], d = (nx() >> 63) ? 2 : 0, x = q[c].col, y = nb[4*x + d]; if (y < 0) continue;
        const double *b = B + 18*x + 9*(d >> 1);
        if (q[c].l[d] >= 0) {
          int e = q[c].l[d]; q[c].l[d] = -1; q[e].l[d + 1] = -1; int g = gap(c, d, y, buf);
          if (!(U() * b[3*q[c].sp + q[e].sp] * g < 1)) { q[c].l[d] = e; q[e].l[d + 1] = c; }
        } else { int g = gap(c, d, y, buf); if (!g) continue; int e = buf[R(g)]; if (U() < b[3*q[c].sp + q[e].sp] * g) { q[c].l[d] = e; q[e].l[d + 1] = c; if ((open & 4) && !closes(c, d)) { q[c].l[d] = -1; q[e].l[d + 1] = -1; } } }
      }
    }
    if (sw < -therm / 10) mu += .4 * alpha * (V0 - V);
    if (sw >= 0 && (sw + 1) % every == 0) {
      double *o = out + (long)((sw + 1) / every - 1) * row; memset(o, 0, row * sizeof(double)); o[0] = V;
      for (int i = 0; i < V; i++) {
        int c = list[i], a = q[c].sp; o[4 + a] += q[c].cl ? 1 : -1;
        if (a != 2 && q[q[c].up].sp == a) { o[1]++; usite[q[c].col]++; }
        for (int d = 0; d < 4; d += 2) if (q[c].l[d] >= 0) { int e = q[c].l[d]; o[2 + d/2]++; if (a != d/2 && q[e].sp == a) { o[1]++; usite[q[c].col] += .5; usite[q[e].col] += .5; } }
        int e = q[c].l[0]; if (e >= 0) e = q[e].l[2]; if (e >= 0) e = q[e].l[1]; if (e >= 0 && q[e].l[3] >= 0) { o[8]++; if (q[e].l[3] == c) o[7]++; }
      }
      for (int t = 0; t < T; t++) o[9 + t] = n[t];
    }
  }
  free(q); free(list); free(fre); free(n); free(first); free(buf); free(nb); free(M2); free(M3);
  return 0;
}
