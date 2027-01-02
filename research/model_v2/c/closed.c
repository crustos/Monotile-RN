/* closed.c -- model_v2, stage T3b: towers.c with no free sides (PLAN.md, Section 7).
   Every tower is a ring in time.  Neighbouring towers are joined by matchings that keep the order in time.
   nb[c][k]: partner of cube c to the +x, -x, +y, -y side.  cap[c][k]: 0 if it is in the other tower, 1 if it is the next layer up, -1 if down. */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static uint64_t s[4];
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t nx(void) { uint64_t r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17; s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45); return r; }
static inline double U(void) { return (nx() >> 11) * 0x1.0p-53; }
static inline int R(int n) { return (int)(((nx() >> 32) * (uint64_t)n) >> 32); }

typedef struct { int up, dn, nb[4], tw, at; int8_t cl, sp, cap[4]; } Cube;
static Cube *C;
static int *list, *fre, V, *first, *n, W;       /* tower r owns the places r W ... r W + W - 1 of C, list (its n[r] cubes) and fre (its W - n[r] free places) */
static int newc(int r) { int c = fre[r * W + W - 1 - n[r]]; C[c].at = n[r]; C[c].tw = r; list[r * W + n[r]++] = c; V++; return c; }
static void del(int c) { int r = C[c].tw, e = list[r * W + --n[r]]; list[r * W + C[c].at] = e; C[e].at = C[c].at; fre[r * W + W - 1 - n[r]] = c; V--; }

/* closed pairs (j, up j) of tower y that face the closed pair (c, up c) on side k, with j of the other colour */
static int gap(int c, int k, int y, int *out) {
  int a = C[c].dn, g = 0, o = k ^ 1, want = !C[c].cl;
  while (a != c && C[a].cap[k]) a = C[a].dn;
  if (a == c) { int i = first[y], e = i; do { if (C[i].cap[o] == 1 && C[i].cl == want) out[g++] = i; i = C[i].up; } while (i != e); }
  else for (int i = C[C[a].nb[k]].up; C[i].cap[o]; i = C[i].up) if (C[i].cap[o] == 1) out[g++] = i;
  return g;
}

/* Clusters of cubes in the two states 2 (time) and q, turned over together (Swendsen and Wang).  A bond of axis a costs J when its two ends are equal and not a.
   Within {2, q} that is a cost J' for equal ends, J' = J if a is the third axis and J / 2 if not, and for a = 2 or q a field of -J/4 or +J/4 on each end (+1 for state 2).
   Cubes in the third state take no part: they are never equal to one that does. */
static int *par_; static double *fld;
static int root(int i) { while (par_[i] != i) i = par_[i] = par_[par_[i]]; return i; }
static void bond(int a, int b, int ax, int q, double J) {
  if (C[b].sp != 2 && C[b].sp != q) return;
  if (ax == 2 || ax == q) { double h = (ax == 2 ? -J : J) / 4; fld[a] += C[a].sp == 2 ? h : -h; fld[b] += C[b].sp == 2 ? h : -h; J /= 2; }
  if (C[a].sp != C[b].sp && U() < 1 - exp(-J)) { int x = root(a), y = root(b); if (x != y) par_[x] = y; }
}
static void clusters(int N, int (*nt)[4], const double *J) {
  int q = nx() >> 63;
  for (int r = 0; r < N; r++) for (int i = 0; i < n[r]; i++) { int c = list[r * W + i]; par_[c] = c; fld[c] = 0; }
  for (int r = 0; r < N; r++) for (int i = 0; i < n[r]; i++) {
    int c = list[r * W + i]; if (C[c].sp != 2 && C[c].sp != q) continue;
    bond(c, C[c].up, 2, q, J[r]);
    for (int k = 0; k < 4; k++) if (C[c].cap[k] == 1) bond(c, C[c].nb[k], k / 2, q, J[r]);
    for (int k = 0; k < 4; k += 2) if (C[c].nb[k] >= 0 && !C[c].cap[k]) bond(c, C[c].nb[k], k / 2, q, (J[r] + J[nt[r][k]]) / 2);
  }
  for (int r = 0; r < N; r++) for (int i = 0; i < n[r]; i++) { int c = list[r * W + i], x = root(c); if (x != c) fld[x] += fld[c]; }
  for (int r = 0; r < N; r++) for (int i = 0; i < n[r]; i++) { int c = list[r * W + i]; if (par_[c] == c) fld[c] = U() * (1 + exp(-2 * fld[c])) < 1; }   /* turned over with probability e^E / (e^E + e^-E) */
  for (int r = 0; r < N; r++) for (int i = 0; i < n[r]; i++) { int c = list[r * W + i]; if ((C[c].sp == 2 || C[c].sp == q) && fld[root(c)] > .5) C[c].sp = 2 + q - C[c].sp; }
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
  double *eJ = malloc(N * sizeof(double)); par_ = malloc((long)cap * sizeof(int)); fld = malloc((long)cap * sizeof(double)); for (int r = 0; r < N; r++) eJ[r] = exp(-J[r]);
  V = 0;
  for (int r = 0; r < N; r++) for (int i = 0; i < W; i++) fre[r * W + i] = r * W + W - 1 - i;
  for (int r = 0; r < N; r++) {
    int f0 = -1, p = -1, par = (r % Lx + r / Lx) & 1;
    for (int k = 0; k < n0; k++) {
      int c = newc(r); C[c].cl = (par + k) & 1; C[c].sp = d == 1 ? 0 : ordered ? C[c].cl : R(d);
      for (int q = 0; q < 4; q++) C[c].nb[q] = nt[r][q] < 0 ? -1 : nt[r][q] * W + k, C[c].cap[q] = 0;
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
        for (int k = 0; k < 4; k++) if (c->nb[k] >= 0) { int q = C[c->nb[k]].sp; if (q != k / 2) w[q] *= c->cap[k] ? eJ[r] : B[r][k]; }
        double u = U() * (w[0] + w[1] + w[2]); c->sp = u < w[0] ? 0 : u < w[0] + w[1] ? 1 : 2;
      }
      if (frozen) continue;
#define ECy(k, a, b) ((a) == (b) && (a) != (k) / 2 && d > 1 ? eJ[y] : 1.)
#define EC(k, a, b) ((a) == (b) && (a) != (k) / 2 && d > 1 ? eJ[r] : 1.)      /* a closed side belongs to one tower */
      if (nx() >> 63) {                                                  /* two layers put in between c and e */
        int c = lst[R(n[r])], e = C[c].up, p = C[c].sp, q = C[e].sp; double dv = V - V0;
        if (n[r] + 2 > W) full++;
        else {
          double u, tot = M3[r][p][q], w = 1; int x, y;
          for (u = U() * tot, x = 0; x < d - 1; x++) { u -= M[r][p][x] * M2[r][x][q]; if (u < 0) break; }
          for (u = U() * M2[r][x][q], y = 0; y < d - 1; y++) { u -= M[r][x][y] * M[r][y][q]; if (u < 0) break; }
          for (int k = 0; k < 4; k++) if (nt[r][k] >= 0) w *= C[c].cap[k] == 1 ? EC(k, p, x) * EC(k, y, q) / EC(k, p, q) : EC(k, x, y);
          if (U() < exp(2 * mu - alpha * (4 * dv + 4)) * w * tot / M[r][p][q] * n[r] / (n[r] + 2.)) {
            int a = newc(r), b = newc(r);
            C[a].sp = x; C[b].sp = y; C[a].cl = !C[c].cl; C[b].cl = C[c].cl;
            for (int k = 0; k < 4; k++) {
              if (nt[r][k] < 0) { C[a].nb[k] = C[b].nb[k] = -1; C[a].cap[k] = C[b].cap[k] = 0; }
              else if (C[c].cap[k] == 1) { C[c].nb[k] = a; C[a].nb[k] = c; C[a].cap[k] = -1; C[b].nb[k] = e; C[b].cap[k] = 1; C[e].nb[k] = b; }
              else { C[a].nb[k] = b; C[a].cap[k] = 1; C[b].nb[k] = a; C[b].cap[k] = -1; }
            }
            C[c].up = a; C[a].dn = c; C[a].up = b; C[b].dn = a; C[b].up = e; C[e].dn = b;
          }
        }
      } else {                                                           /* two layers taken out */
        int a = lst[R(n[r])], b = C[a].up, go = n[r] > 2; tri[0]++;
        for (int k = 0; k < 4 && go; k++) go = nt[r][k] < 0 || C[a].cap[k] == 1 || (C[a].cap[k] == -1 && C[b].cap[k] == 1);
        if (go) {
          int c = C[a].dn, e = C[b].up, p = C[c].sp, q = C[e].sp, x = C[a].sp, y = C[b].sp; double dv = V - V0, w = 1;
          for (int k = 0; k < 4; k++) if (nt[r][k] >= 0) w *= C[a].cap[k] == -1 ? EC(k, p, x) * EC(k, y, q) / EC(k, p, q) : EC(k, x, y);
          if (U() * w < exp(-2 * mu - alpha * (4 - 4 * dv)) * M[r][p][q] / M3[r][p][q] * n[r] / (n[r] - 2.)) {
            for (int k = 0; k < 4; k++) if (nt[r][k] >= 0 && C[a].cap[k] == -1) { C[c].nb[k] = e; C[e].nb[k] = c; }
            C[c].up = e; C[e].dn = c; if (first[r] == a || first[r] == b) first[r] = e; del(a); del(b); ok[0]++;
          }
        }
      }
      for (int m = 0; m < 2; m++) {                                      /* two closed pairs <-> two matches */
        int c = lst[R(n[r])], e = C[c].up, k = 2 * (nx() >> 63), o = k + 1, y = nt[r][k]; if (y < 0) continue;
        tri[1]++;
        if (C[c].cap[k] == 1) {
          int g = gap(c, k, y, buf); if (!g) continue;
          int i = buf[R(g)], j = C[i].up;
          if (U() * EC(k, C[c].sp, C[e].sp) * ECy(k, C[i].sp, C[j].sp) < g * E(k, C[c].sp, C[i].sp, r) * E(k, C[e].sp, C[j].sp, r)) {
            C[c].nb[k] = i; C[i].nb[o] = c; C[e].nb[k] = j; C[j].nb[o] = e; C[c].cap[k] = C[e].cap[k] = C[i].cap[o] = C[j].cap[o] = 0; ok[1]++; }
        } else if (!C[c].cap[k] && !C[e].cap[k] && C[e].nb[k] == C[C[c].nb[k]].up) {
          int i = C[c].nb[k], j = C[e].nb[k];
          C[c].nb[k] = e; C[e].nb[k] = c; C[i].nb[o] = j; C[j].nb[o] = i; C[c].cap[k] = C[i].cap[o] = 1; C[e].cap[k] = C[j].cap[o] = -1;
          int g = gap(c, k, y, buf);
          if (U() * g * E(k, C[c].sp, C[i].sp, r) * E(k, C[e].sp, C[j].sp, r) < EC(k, C[c].sp, C[e].sp) * ECy(k, C[i].sp, C[j].sp)) ok[1]++;
          else { C[c].nb[k] = i; C[i].nb[o] = c; C[e].nb[k] = j; C[j].nb[o] = e; C[c].cap[k] = C[e].cap[k] = C[i].cap[o] = C[j].cap[o] = 0; }
        }
      }
      for (int m = 0; m < 4; m++) {                                      /* a match slides over a closed pair */
        int c = lst[R(n[r])], h = nx() >> 63, k = R(4); if (nt[r][k] < 0 || C[c].cap[k]) continue;
        int a = h ? C[c].up : C[c].dn, b = h ? C[a].up : C[a].dn, i = C[c].nb[k]; if (C[a].cap[k] != (h ? 1 : -1)) continue;
        if (U() * E(k, C[c].sp, C[i].sp, r) * EC(k, C[a].sp, C[b].sp) < E(k, C[b].sp, C[i].sp, r) * EC(k, C[c].sp, C[a].sp)) {
          C[b].nb[k] = i; C[i].nb[k ^ 1] = b; C[b].cap[k] = 0; C[c].nb[k] = a; C[a].nb[k] = c; C[c].cap[k] = h ? 1 : -1; C[a].cap[k] = h ? -1 : 1; }
      }
    }
    if (d > 1) clusters(N, nt, J);
    if (sw > -therm + therm / 10 && sw < -therm / 4) mu += 2 * alpha * (V0 - V) * .05;   /* slower than V itself answers */
    if (sw >= 0 && (sw + 1) % every == 0) {
      double *o = out + ((sw + 1) / every - 1) * row; memset(o, 0, row * sizeof(double)); o[0] = V;
      for (int r = 0; r < N; r++) o[19 + r] = n[r];
      for (int r = 0; r < N; r++) for (int i = 0; i < n[r]; i++) {
        Cube *c = C + list[r * W + i]; int q = c->sp; double v = c->cl ? 1 : -1;
        double u = d > 1 && q == C[c->up].sp && q != 2; o[3] += u; o[19 + N + r] += u;
        for (int k = 0; k < 4; k++) if (c->cap[k] == 1 && d > 1 && C[c->nb[k]].sp == q && q != k / 2) { o[3]++; o[19 + N + r]++; }
        for (int k = 0; k < 4; k += 2) if (c->nb[k] >= 0 && !c->cap[k]) { o[1 + k / 2]++; if (d > 1 && C[c->nb[k]].sp == q && q != k / 2) { o[3]++; o[19 + N + r] += .5; o[19 + N + nt[r][k]] += .5; } }
        o[4 + q] += v; o[7 + q] += v * cx[r]; o[10 + q] += v * sx[r]; o[13 + q] += v * cy[r]; o[16 + q] += v * sy[r];
      }
    }
  }
  acc[0] = ok[0] / (tri[0] + 1e-9); acc[1] = ok[1] / (tri[1] + 1e-9); acc[2] = mu; acc[3] = full;
  free(eJ); free(par_); free(fld); free(C); free(list); free(fre); free(first); free(buf); free(nt); free(n); free(M); free(M2); free(M3); free(B); free(cx); free(sx); free(cy); free(sy);
  return 0;
}
