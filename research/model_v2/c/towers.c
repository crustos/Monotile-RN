/* towers.c -- model_v2: towers of cubes on a plane, each with a fluctuating number of layers (PLAN.md, Section 1).
   Every tower is a ring in time.  Neighbouring towers are joined by matchings that keep the order in time.
   nb[c][k]: partner of cube c to the +x, -x, +y, -y side, or -1.  Called from m2_towers.py through ctypes. */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static uint64_t s[4];
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t nx(void) { uint64_t r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17; s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45); return r; }
static inline double U(void) { return (nx() >> 11) * 0x1.0p-53; }
static inline int R(int n) { return (int)(((nx() >> 32) * (uint64_t)n) >> 32); }

typedef struct { int up, dn, nb[4], tw, at; int8_t cl, sp; } Cube;
static Cube *C;
static int *list, *fre, V, *first, *n, W;       /* tower r owns the places r W ... r W + W - 1 of C, list (its n[r] cubes) and fre (its W - n[r] free places) */
static int newc(int r) { int c = fre[r * W + W - 1 - n[r]]; C[c].at = n[r]; C[c].tw = r; list[r * W + n[r]++] = c; V++; return c; }
static void del(int c) { int r = C[c].tw, e = list[r * W + --n[r]]; list[r * W + C[c].at] = e; C[e].at = C[c].at; fre[r * W + W - 1 - n[r]] = c; V--; }

/* cubes of tower y that the free side k of c could be matched to */
static int gap(int c, int k, int y, int *out) {
  int a = C[c].dn, b = C[c].up, g = 0, o = k ^ 1, want = !C[c].cl;
  while (a != c && C[a].nb[k] < 0) a = C[a].dn;
  if (a == c) { int i = first[y], e = i; do { if (C[i].nb[o] < 0 && C[i].cl == want) out[g++] = i; i = C[i].up; } while (i != e); }
  else {
    while (C[b].nb[k] < 0) b = C[b].up;
    int hi = C[b].nb[k];
    for (int i = C[C[a].nb[k]].up; i != hi; i = C[i].up) if (C[i].cl == want) out[g++] = i;
  }
  return g;
}

/* J: coupling of each tower (the mean of two is used between them); f: weight of a match; d = 3 directors or 1 (no matter);
   per: periodic; frozen: matchings stay perfect.  out, one row per measurement: V, matches along x and y, violated bonds,
   M_s = sum of colour over cubes in state s (3), the same at the smallest wave along x (re 3, im 3) and y (re 3, im 3), n of each tower, violated bonds of each tower */
int run(int Lx, int Ly, int n0, int d, const double *J, double f, double alpha, int therm, int nmeas, int every, int per, int frozen, int ordered, double mu0, uint64_t seed, double *out, double *acc) {
  int N = Lx * Ly, cap, full = 0; W = 6 * n0 + 64; cap = N * W;
  uint64_t z = seed * 0x9E3779B97F4A7C15ULL + 777;
  for (int i = 0; i < 4; i++) { z += 0x9E3779B97F4A7C15ULL; uint64_t t = z; t = (t ^ (t >> 30)) * 0xBF58476D1CE4E5B9ULL; t = (t ^ (t >> 27)) * 0x94D049BB133111EBULL; s[i] = t ^ (t >> 31); }
  C = malloc((long)cap * sizeof(Cube)); list = malloc((long)cap * sizeof(int)); fre = malloc((long)cap * sizeof(int)); first = malloc(N * sizeof(int));
  int *buf = malloc((long)cap * sizeof(int)), (*nt)[4] = malloc(N * sizeof(*nt)); n = calloc(N, sizeof(int));
  double (*M)[3][3] = malloc(N * sizeof(*M)), (*M2)[3][3] = malloc(N * sizeof(*M)), (*M3)[3][3] = malloc(N * sizeof(*M)), (*B)[4] = malloc(N * sizeof(*B));
  for (int r = 0; r < N; r++) {
    int x = r % Lx, y = r / Lx;
    nt[r][0] = (per || x < Lx - 1) ? y * Lx + (x + 1) % Lx : -1; nt[r][1] = (per || x > 0) ? y * Lx + (x + Lx - 1) % Lx : -1;
    nt[r][2] = (per || y < Ly - 1) ? ((y + 1) % Ly) * Lx + x : -1; nt[r][3] = (per || y > 0) ? ((y + Ly - 1) % Ly) * Lx + x : -1;
    for (int k = 0; k < 4; k++) B[r][k] = nt[r][k] < 0 ? 1 : exp(-(J[r] + J[nt[r][k]]) / 2);
    for (int a = 0; a < d; a++) for (int b = 0; b < d; b++) M[r][a][b] = d == 1 ? 1. : (a == b && a != 2 ? exp(-J[r]) : 1.) / 3;    /* 1/3 is only a shift of mu */
    for (int a = 0; a < d; a++) for (int b = 0; b < d; b++) { double t = 0; for (int c = 0; c < d; c++) t += M[r][a][c] * M[r][c][b]; M2[r][a][b] = t; }
    for (int a = 0; a < d; a++) for (int b = 0; b < d; b++) { double t = 0; for (int c = 0; c < d; c++) t += M[r][a][c] * M2[r][c][b]; M3[r][a][b] = t; }
  }
  V = 0;
  for (int r = 0; r < N; r++) for (int i = 0; i < W; i++) fre[r * W + i] = r * W + W - 1 - i;
  for (int r = 0; r < N; r++) {
    int f0 = -1, p = -1, par = (r % Lx + r / Lx) & 1;
    for (int k = 0; k < n0; k++) {
      int c = newc(r); C[c].cl = (par + k) & 1; C[c].sp = d == 1 ? 0 : ordered ? C[c].cl : R(d);
      for (int q = 0; q < 4; q++) C[c].nb[q] = nt[r][q] < 0 ? -1 : nt[r][q] * W + k;
      if (p < 0) f0 = c; else { C[p].up = c; C[c].dn = p; }
      p = c;
    }
    C[p].up = f0; C[f0].dn = p; first[r] = f0;
  }
  double V0 = (double)N * n0, mu = mu0, tri[2] = {0, 0}, ok[2] = {0, 0};
  int row = 19 + 2 * N;
  double *cx = malloc(N * sizeof(double)), *sx = malloc(N * sizeof(double)), *cy = malloc(N * sizeof(double)), *sy = malloc(N * sizeof(double));
  for (int r = 0; r < N; r++) { double a = 2 * M_PI * (r % Lx) / Lx, b = 2 * M_PI * (r / Lx) / Ly; cx[r] = cos(a); sx[r] = sin(a); cy[r] = cos(b); sy[r] = sin(b); }
#define E(k, a, b, r) ((a) == (b) && (a) != (k) / 2 && d > 1 ? B[r][k] : 1.)
  for (long sw = -therm; sw < (long)nmeas * every; sw++) {
    for (int r = 0; r < N; r++) for (int t = 0, *lst = list + r * W; t < n0; t++) {       /* tower by tower, to stay in the cache */
      if (d > 1) {                                                       /* one director */
        Cube *c = C + lst[R(n[r])]; int a = C[c->dn].sp, b = C[c->up].sp; double w[3];
        for (int q = 0; q < 3; q++) w[q] = M[r][a][q] * M[r][q][b];
        for (int k = 0; k < 4; k++) if (c->nb[k] >= 0) { int q = C[c->nb[k]].sp; if (q != k / 2) w[q] *= B[r][k]; }
        double u = U() * (w[0] + w[1] + w[2]); c->sp = u < w[0] ? 0 : u < w[0] + w[1] ? 1 : 2;
      }
      if (frozen) continue;
      if (nx() >> 63) {                                                  /* two layers put in */
        int c = lst[R(n[r])], e = C[c].up, p = C[c].sp, q = C[e].sp; double dv = V - V0;
        if (n[r] + 2 > W) full++;
        else if (U() < exp(2 * mu - alpha * (4 * dv + 4)) * M3[r][p][q] / M[r][p][q] * n[r] / (n[r] + 2.)) {
          double u, tot = M3[r][p][q]; int x, y;
          for (u = U() * tot, x = 0; x < d - 1; x++) { u -= M[r][p][x] * M2[r][x][q]; if (u < 0) break; }
          for (u = U() * M2[r][x][q], y = 0; y < d - 1; y++) { u -= M[r][x][y] * M[r][y][q]; if (u < 0) break; }
          int a = newc(r), b = newc(r);
          C[a].sp = x; C[b].sp = y; C[a].cl = !C[c].cl; C[b].cl = C[c].cl;
          for (int k = 0; k < 4; k++) C[a].nb[k] = C[b].nb[k] = -1;
          C[c].up = a; C[a].dn = c; C[a].up = b; C[b].dn = a; C[b].up = e; C[e].dn = b;
        }
      } else {                                                           /* two layers taken out */
        int a = lst[R(n[r])], b = C[a].up, free = n[r] > 2; tri[0]++;
        for (int k = 0; k < 4 && free; k++) free = C[a].nb[k] < 0 && C[b].nb[k] < 0;
        if (free) {
          int c = C[a].dn, e = C[b].up, p = C[c].sp, q = C[e].sp; double dv = V - V0;
          if (U() < exp(-2 * mu - alpha * (4 - 4 * dv)) * M[r][p][q] / M3[r][p][q] * n[r] / (n[r] - 2.)) {
            C[c].up = e; C[e].dn = c; if (first[r] == a || first[r] == b) first[r] = e; del(a); del(b); ok[0]++;
          }
        }
      }
      for (int m = 0; m < 4; m++) {                                      /* a match made or undone */
        int c = lst[R(n[r])], k = 2 * (m & 1), y = nt[r][k]; if (y < 0) continue;
        int e = C[c].nb[k]; tri[1]++;
        if (e >= 0) {
          C[c].nb[k] = -1; C[e].nb[k + 1] = -1; int g = gap(c, k, y, buf);
          if (U() * (f * E(k, C[c].sp, C[e].sp, r) * g) < 1) ok[1]++; else { C[c].nb[k] = e; C[e].nb[k + 1] = c; }
        } else {
          int g = gap(c, k, y, buf); if (!g) continue;
          e = buf[R(g)]; if (U() < f * E(k, C[c].sp, C[e].sp, r) * g) { C[c].nb[k] = e; C[e].nb[k + 1] = c; ok[1]++; }
        }
      }
    }
    if (sw > -therm + therm / 10 && sw < -therm / 4) mu += 2 * alpha * (V0 - V) * .05;   /* slower than V itself answers */
    if (sw >= 0 && (sw + 1) % every == 0) {
      double *o = out + ((sw + 1) / every - 1) * row; memset(o, 0, row * sizeof(double)); o[0] = V;
      for (int r = 0; r < N; r++) o[19 + r] = n[r];
      for (int r = 0; r < N; r++) for (int i = 0; i < n[r]; i++) {
        Cube *c = C + list[r * W + i]; int q = c->sp; double v = c->cl ? 1 : -1;
        double u = d > 1 && q == C[c->up].sp && q != 2; o[3] += u; o[19 + N + r] += u;
        for (int k = 0; k < 4; k += 2) if (c->nb[k] >= 0) { o[1 + k / 2]++; if (d > 1 && C[c->nb[k]].sp == q && q != k / 2) { o[3]++; o[19 + N + r] += .5; o[19 + N + nt[r][k]] += .5; } }
        o[4 + q] += v; o[7 + q] += v * cx[r]; o[10 + q] += v * sx[r]; o[13 + q] += v * cy[r]; o[16 + q] += v * sy[r];
      }
    }
  }
  acc[0] = ok[0] / (tri[0] + 1e-9); acc[1] = ok[1] / (tri[1] + 1e-9); acc[2] = mu; acc[3] = full;
  free(C); free(list); free(fre); free(first); free(buf); free(nt); free(n); free(M); free(M2); free(M3); free(B); free(cx); free(sx); free(cy); free(sy);
  return 0;
}
