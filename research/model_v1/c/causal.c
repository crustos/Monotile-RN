/* causal.c - directors on histories of even spaces whose shape is free (stage S7b).  See PLAN.md, S7b.
 * White cubes 0..h-1, black H..H+h-1 (H = room).  p[c][x]: the cube across side c = 2*axis + 0/1.  ori[a][x]: which side of axis a is the later one.
 * usage: causal A B C n0 gamma J therm meas every seed dump nmin nmax eps [mu|tune [melt]]
 *   start: two copies of an A x B x C box; T = A + B + C never changes.  mu is tuned during the first half of therm unless given.
 *   nmin/nmax: hard walls.  dump 1: print the space instead.
 * prints: n V hinges h2 k2 kmax D/3n mx my distance acc_swap acc_pair mu T N(0) ... N(T-1)   (N: a cube counts 1/3 in each of its three layers) */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int H, h, *p[6], *t, *mark, stamp, *q; static unsigned char *ori[3];
static uint64_t s[4];
static inline uint64_t rl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static uint64_t rn(void) { uint64_t r = rl(s[1] * 5, 7) * 9, u = s[1] << 17; s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= u; s[3] = rl(s[3], 45); return r; }
static double ru(void) { return (rn() >> 11) * 0x1.0p-53; }
static int ri(int m) { return (int)(((__uint128_t)rn() * (unsigned)m) >> 64); }
static void sd(uint64_t x) { for (int i = 0; i < 4; i++) { x += 0x9e3779b97f4a7c15ull; uint64_t z = x; z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull; z = (z ^ (z >> 27)) * 0x94d049bb133111ebull; s[i] = z ^ (z >> 31); } }
static inline int bad(int a, int b, int ax) { return a == b && a != ax; }
static double sq(int k) { double z = k - 2; return z * z; }
static inline int rc(void) { int x = ri(2 * h); return x < h ? x : x - h + H; }

/* half length of the ring (c,d) through white x; *at = place of white y on it or -1 */
static int cyc(int c, int d, int x, int y, int *at) { int w = x, l = 0; *at = -1; do { if (w == y) *at = l; w = p[d][p[c][w]]; l++; } while (w != x); return l; }
static inline int up(int a, int bit, int x) { return ori[a][x] != bit; }
/* the vertex of type C that holds x: 0 good, 1 first, 2 last, 3 breaks the rule.  Its cubes get mark = stamp */
static int vtx(const int *C, int x) {
    int A = 0, B = 0, mix = 0, m0 = -1, u0 = 0; stamp++; mark[x] = stamp; q[B++] = x;
    while (A < B) { int u = q[A++], k = 0; for (int i = 0; i < 3; i++) { k += up(C[i] / 2, C[i] & 1, u); int v = p[C[i]][u]; if (mark[v] != stamp) { mark[v] = stamp; q[B++] = v; } }
        if (k == 0 || k == 3) u0 = k; else { mix++; m0 = u; } }
    if (!mix) return u0 ? 1 : 2;
    int l = 0, from = -1, w = m0;
    do { int e = -1; for (int i = 0; i < 3; i++) { int j = (i + 1) % 3, k = (i + 2) % 3; if (up(C[j] / 2, C[j] & 1, w) != up(C[k] / 2, C[k] & 1, w) && i != from) { e = i; break; } } w = p[C[e]][w]; from = e; l++; } while (w != m0);
    return l == mix ? 0 : 3;
}
static double gam, J, mu, eps; static int n0, nmin, nmax; static long trs, acs, trp, acp;
#define TYPE(b) {(b) & 1, 2 + ((b) >> 1 & 1), 4 + ((b) >> 2 & 1)}

static void swap_move(void) { /* sides of two white cubes that share two adjacent edges are joined the other way */
    trs++; int c = ri(6), a = ri(h), ax = c / 2, y = 2 * ((ax + 1) % 3), z = 2 * ((ax + 2) % 3), d[4] = {y, z, y + 1, z + 1}, k = ri(4), at; int l0 = cyc(c, d[k], a, a, &at);
    if (l0 < 2) return; int j = 1 + ri(l0 - 1), w = a; for (int i = 0; i < j; i++) w = p[d[k]][p[c][w]];
    if (ori[y / 2][w] != ori[y / 2][a] || ori[z / 2][w] != ori[z / 2][a]) return;
    int a2 = w, b = p[c][a], b2 = p[c][a2], m = 0, sh[4], ca[4], cb[4]; double dS = 0, fw = 0, bw = 0;
    for (int i = 0; i < 4; i++) { int l = cyc(c, d[i], a, a2, &at); ca[i] = at; cb[i] = l; sh[i] = at >= 0;
        if (at >= 0) { m++; fw += 1.0 / (l - 1); dS += sq(at) + sq(l - at) - sq(l); } else { int x, l2 = cyc(c, d[i], a2, a, &x); bw += 1.0 / (l + l2 - 1); dS += sq(l + l2) - sq(l) - sq(l2); } }
    (void)ca; (void)cb;
    if (m != 2 || sh[0] == sh[2]) return;
    double e = -gam * dS - J * (bad(t[a], t[b2], ax) + bad(t[a2], t[b], ax) - bad(t[a], t[b], ax) - bad(t[a2], t[b2], ax));
    if (ru() * fw >= exp(e) * bw) return;
    int bal[4] = {0};
    for (int i = 0; i < 4; i++) { int C[3] = {c, d[i], d[(i + 1) % 4]}; bal[vtx(C, a)]++; int two = mark[a2] != stamp; if (!sh[i] && !sh[(i + 1) % 4] && !two) return; if (two) bal[vtx(C, a2)]++; }
    p[c][a] = b2; p[c][b2] = a; p[c][a2] = b; p[c][b] = a2;
    for (int i = 0; i < 4 && !bal[3]; i++) { int C[3] = {c, d[i], d[(i + 1) % 4]}, v = vtx(C, a); if (v == 3) bal[3]++; else bal[v]--; if (mark[a2] != stamp) { v = vtx(C, a2); if (v == 3) bal[3]++; else bal[v]--; } }
    if (bal[1] || bal[2] || bal[3]) { p[c][a] = b; p[c][b] = a; p[c][a2] = b2; p[c][b2] = a2; return; }
    acs++;
}

/* --- twins.  sets of sides S (bit mask) that form a disc holding all three axes' worth of directions; root = a side adjacent to all others in S */
static int nS, Sm[64], Sr[64];
static int opp(int c, int d) { return c != d && c / 2 == d / 2; }
static void sets(void) { for (int m = 1; m < 63; m++) { int k = __builtin_popcount(m); if (k < 2 || k > 4) continue; int r = -1; for (int c = 0; c < 6; c++) if (m >> c & 1 && !(m >> (c ^ 1) & 1)) r = r < 0 ? c : r;
        if (r < 0) continue; if (k == 4) { int full = 0; for (int a = 0; a < 3; a++) full += (m >> 2 * a & 3) == 3; if (full != 1) continue; } Sm[nS] = m; Sr[nS++] = r; } }
/* sum of (k/2-2)^2 over the rings through white v and black u, each once */
static double rings_uv(int v, int u) { double e = 0; for (int c = 0; c < 6; c++) for (int d = c + 1; d < 6; d++) if (!opp(c, d)) { int l = 0, w = v, has = 0; do { int b = p[c][w]; if (b == u) has = 1; w = p[d][b]; l++; } while (w != v); e += sq(l);
        if (!has) { l = 0; w = p[c][u]; int w0 = w; do { w = p[c][p[d][w]]; l++; } while (w != w0); e += sq(l); } } return e; }
/* the same over the rings through the faces A[c]-p[c][A[c]], c in S; and the product of half lengths of the rings that the proposal draws from */
static double rings_S(int m, int r, const int *A, double *prod) { double e = 0; int at; *prod = 1; for (int c = 0; c < 6; c++) for (int d = c + 1; d < 6; d++) if (!opp(c, d) && ((m >> c & 1) || (m >> d & 1))) { int l = cyc(c, d, (m >> c & 1) ? A[c] : A[d], -1, &at); e += sq(l); if ((c == r && (m >> d & 1)) || (d == r && (m >> c & 1))) *prod *= l; } return e; }
static int bal_uv(int v, int u, int *bal, int sg) { for (int b = 0; b < 8; b++) { int C[3] = TYPE(b), x = vtx(C, v); if (x == 3) return 0; bal[x] += sg; if (mark[u] != stamp) { x = vtx(C, u); if (x == 3) return 0; bal[x] += sg; } } return 1; }
static int bal_S(int m, const int *A, int *bal, int sg) { for (int b = 0; b < 8; b++) { int C[3] = TYPE(b), i = 0; while (i < 3 && !(m >> C[i] & 1)) i++; if (i == 3) continue; int x = vtx(C, A[C[i]]); if (x == 3) return 0; bal[x] += sg; } return 1; }
static double vol(int n) { return mu * n - eps * (double)(n - n0) * (n - n0); }
static double dirS(int m, const int *A, const int *B) { double e = 0; for (int c = 0; c < 6; c++) if (m >> c & 1) e += bad(t[A[c]], t[B[c]], c / 2); return e; }
static double dirU(int v, int u) { double e = 0; for (int c = 0; c < 6; c++) { e += bad(t[v], t[p[c][v]], c / 2); if (p[c][u] != v) e += bad(t[u], t[p[c][u]], c / 2); } return e; }

static void insert(void) {
    trp++; int i = ri(nS), m = Sm[i], r = Sr[i], A[6], B[6], at; if (2 * h + 2 > nmax) return;
    A[r] = ri(h);
    for (int d = 0; d < 6; d++) if (d != r && (m >> d & 1)) { int l = cyc(r, d, A[r], -1, &at), j = ri(l), w = A[r]; while (j--) w = p[d][p[r][w]]; A[d] = w; }
    for (int c = 0; c < 6; c++) if (c != r && (m >> c & 1)) for (int d = c + 1; d < 6; d++) if (d != r && (m >> d & 1) && !opp(c, d)) { cyc(c, d, A[c], A[d], &at); if (at < 0) return; }
    int o[3] = {-1, -1, -1}; for (int c = 0; c < 6; c++) if (m >> c & 1) { B[c] = p[c][A[c]]; for (int a = 0; a < 3; a++) if (a != c / 2) { if (o[a] < 0) o[a] = ori[a][A[c]]; else if (o[a] != ori[a][A[c]]) return; } }
    double prod, e0 = rings_S(m, r, A, &prod), D0 = dirS(m, A, B); int bal[4] = {0}; int v = h, u = H + h;
    double lw = vol(2 * h + 2) - vol(2 * h) + log(9.0 * prod * h / (h + 1)) + gam * e0 + J * D0, x = log(1 - ru());
    for (int a = 0; a < 3; a++) ori[a][v] = ori[a][u] = o[a];
    t[v] = ri(3); t[u] = ri(3); mark[v] = mark[u] = 0;
    /* the vertices as they are, before the cut */ bal_S(m, A, bal, 1);
    for (int c = 0; c < 6; c++) { if (m >> c & 1) { p[c][u] = A[c]; p[c][A[c]] = u; p[c][v] = B[c]; p[c][B[c]] = v; } else { p[c][u] = v; p[c][v] = u; } }
    lw += -gam * rings_uv(v, u) - J * dirU(v, u);
    if (x < lw && bal_uv(v, u, bal, -1) && !bal[1] && !bal[2]) { h++; acp++; return; }
    for (int c = 0; c < 6; c++) if (m >> c & 1) { p[c][A[c]] = B[c]; p[c][B[c]] = A[c]; }
}
static void rename_(int from, int to) { if (from == to) return; for (int c = 0; c < 6; c++) { p[c][to] = p[c][from]; p[c][p[c][to]] = to; } for (int a = 0; a < 3; a++) ori[a][to] = ori[a][from]; t[to] = t[from]; }
static void remove_(void) {
    trp++; int i = ri(nS), m = Sm[i], r = Sr[i], v = ri(h), u = -1, A[6], B[6]; if (2 * h - 2 < nmin) return;
    for (int c = 0; c < 6; c++) if (!(m >> c & 1)) { if (u < 0) u = p[c][v]; else if (p[c][v] != u) return; }
    for (int c = 0; c < 6; c++) if (m >> c & 1) { if (p[c][v] == u) return; A[c] = p[c][u]; B[c] = p[c][v]; }
    /* edges and vertices inside the disc must differ on its two sides */
    for (int c = 0; c < 6; c++) for (int d = c + 1; d < 6; d++) if (!opp(c, d) && (m >> c & 1) && (m >> d & 1)) { int w = v; do { if (p[c][w] == u) return; w = p[d][p[c][w]]; } while (w != v); }
    for (int b = 0; b < 8; b++) { int C[3] = TYPE(b); if ((m >> C[0] & 1) && (m >> C[1] & 1) && (m >> C[2] & 1)) { vtx(C, v); if (mark[u] == stamp) return; } }
    double prod, lw = vol(2 * h - 2) - vol(2 * h) + gam * rings_uv(v, u) + J * dirU(v, u), x = log(1 - ru()); int bal[4] = {0};
    if (!bal_uv(v, u, bal, 1)) return;
    for (int c = 0; c < 6; c++) if (m >> c & 1) { p[c][A[c]] = B[c]; p[c][B[c]] = A[c]; }
    lw += -gam * rings_S(m, r, A, &prod) - J * dirS(m, A, B) - log(9.0 * prod * (h - 1) / h);
    if (x < lw && bal_S(m, A, bal, -1) && !bal[1] && !bal[2]) { acp++; rename_(h - 1, v); rename_(H + h - 1, u); h--; return; }
    for (int c = 0; c < 6; c++) if (m >> c & 1) { p[c][A[c]] = u; p[c][B[c]] = v; }
}
static double w1[7];
static void heat(void) { for (int i = 0; i < 2 * h; i++) { int x = rc(), k[3] = {0, 0, 0}; for (int c = 0; c < 6; c++) { int u = t[p[c][x]]; if (u != c / 2) k[u]++; }
    double a = w1[k[0]], b = a + w1[k[1]], z = b + w1[k[2]], r = ru() * z; t[x] = r < a ? 0 : r < b ? 1 : 2; } }
int main(int g, char **v) {
    if (g < 15) return 1;
    int S[3] = {atoi(v[1]), atoi(v[2]), atoi(v[3])}; n0 = atoi(v[4]); gam = atof(v[5]); J = atof(v[6]); long th = atol(v[7]), me = atol(v[8]), ev = atol(v[9]); sd(atoll(v[10])); int dump = atoi(v[11]);
    nmin = atoi(v[12]); nmax = atoi(v[13]); eps = atof(v[14]); int fixmu = g > 15 && strcmp(v[15], "tune"); mu = fixmu ? atof(v[15]) : -2; long melt = g > 16 ? atol(v[16]) : 0; if (melt) { fixmu = 0; mu = -3; }
    int vol0 = S[0] * S[1] * S[2]; H = (nmax > 2 * vol0 ? nmax : 2 * vol0) / 2 + 4; h = vol0; int M = 2 * H;
    for (int c = 0; c < 6; c++) p[c] = malloc(M * sizeof(int)); for (int a = 0; a < 3; a++) ori[a] = calloc(M, 1);
    t = malloc(M * sizeof(int)); mark = calloc(M, sizeof(int)); q = malloc(M * sizeof(int)); int *nm = malloc(2 * vol0 * sizeof(int)), W = 0, Bk = H;
#define ID(x, y, z, o) ((x) + S[0] * ((y) + S[1] * (z)) + (o) * vol0)
    for (int o = 0; o < 2; o++) for (int z = 0; z < S[2]; z++) for (int y = 0; y < S[1]; y++) for (int x = 0; x < S[0]; x++) nm[ID(x, y, z, o)] = (x + y + z + o) & 1 ? Bk++ : W++;
    for (int o = 0; o < 2; o++) for (int z = 0; z < S[2]; z++) for (int y = 0; y < S[1]; y++) for (int x = 0; x < S[0]; x++) { int me_ = nm[ID(x, y, z, o)]; t[me_] = ri(3);
        for (int c = 0; c < 6; c++) { int X[3] = {x, y, z}, a = c / 2, o2 = o, up_ = (X[a] & 1) ^ (c & 1); if (up_) ori[a][me_] = c & 1; X[a] += up_ ? 1 : -1; if (X[a] < 0 || X[a] >= S[a]) { X[a] -= up_ ? 1 : -1; o2 = 1 - o; } p[c][me_] = nm[ID(X[0], X[1], X[2], o2)]; } }
    for (int i = 0; i < 7; i++) w1[i] = exp(-J * i);
    sets(); int *vid = malloc(8L * M * sizeof(int)), *ht = malloc((3L * M + 64) * sizeof(int)), *qv = malloc((3L * M + 64) * sizeof(int)), *nb = malloc(24L * M * sizeof(int)), *of = malloc((3L * M + 65) * sizeof(int)), *lv = malloc(M * sizeof(int));
    double muav = 0; long mun = 0;
    if (melt) { double g0 = gam; gam = 0; for (long i = 0; i < melt; i++) { for (int j = 0, N = 3 * n0 / 2; j < N; j++) { swap_move(); if (rn() & 1) insert(); else remove_(); } mu -= 0.04 * eps * (2 * h - n0); } gam = g0; } /* a compact start */
    for (long it = -th; it < me; it++) {
        for (int i = 0, N = 3 * n0 / 2; i < N; i++) /* a fixed number: one that depends on h would spoil the balance between sizes */ { swap_move(); if (rn() & 1) insert(); else remove_(); }
        heat();
        if (it < 0 && !fixmu) { if (it < -th / 2) { mu -= 2.0 * eps * 0.02 * (2 * h - n0); if (it > -3 * th / 4) { muav += mu; mun++; } } else if (mun) { mu = muav / mun; mun = 0; } }
        if (it < 0 || it % ev) continue;
        int n = 2 * h;
        if (dump) { printf("%d ", n); for (int c = 0; c < 6; c++) for (int x = 0; x < h; x++) printf("%d ", p[c][x] - H); for (int k = 0; k < 4; k++) for (int x = 0; x < n; x++) { int y = x < h ? x : x - h + H; printf("%d ", k ? ori[k - 1][y] : t[y]); } puts(""); continue; }
        double E = 0, h1 = 0, h2 = 0, k2 = 0; int km = 0;
        for (int c = 0; c < 6; c++) for (int d = c + 1; d < 6; d++) if (!opp(c, d)) { stamp++; for (int x = 0; x < h; x++) if (mark[x] != stamp) { int w = x, l = 0; do { mark[w] = stamp; w = p[d][p[c][w]]; l++; } while (w != x); E++; h1 += l != 2; h2 += sq(l); k2 += l == 1; if (l > km) km = l; } }
        double D = 0, m[3] = {0, 0, 0}; for (int c = 0; c < 6; c++) for (int x = 0; x < h; x++) D += bad(t[x], t[p[c][x]], c / 2);
        for (int x = 0; x < h; x++) { m[t[x]]++; m[t[H + x]]--; }
        double dist = 0; for (int r = 0; r < 8; r++) { int x = rc(), A = 0, B = 0; double sum = 0; stamp++; mark[x] = stamp; q[B++] = x; lv[x] = 0; while (A < B) { int u = q[A++]; sum += lv[u]; for (int c = 0; c < 6; c++) { int y = p[c][u]; if (mark[y] != stamp) { mark[y] = stamp; lv[y] = lv[u] + 1; q[B++] = y; } } } if (B != n) { puts("DISCONNECTED"); return 2; } dist += sum / n / 8; }
        int nv = 0; for (int b = 0; b < 8; b++) { int C[3] = TYPE(b); for (int i = 0; i < n; i++) vid[8 * (i < h ? i : i - h + H) + b] = -1;
            for (int i = 0; i < n; i++) { int x = i < h ? i : i - h + H; if (vid[8 * x + b] >= 0) continue; if (vtx(C, x) == 3) { puts("ACAUSAL"); return 5; } int K = 0, A = 0; vid[8 * x + b] = nv; q[K++] = x; while (A < K) { int u = q[A++]; for (int j = 0; j < 3; j++) { int w = p[C[j]][u]; if (vid[8 * w + b] < 0) { vid[8 * w + b] = nv; q[K++] = w; } } } nv++; } }
        if ((int)E != nv + 2 * n) { puts("EULER"); return 3; }
        for (int i = 0; i <= nv; i++) { ht[i] = 1 << 30; of[i] = 0; } int A = 0, K = 0, lo = 0, hi = 0;
        for (int i = 0; i < n; i++) { int x = i < h ? i : i - h + H; for (int b = 0; b < 8; b++) of[vid[8 * x + b] + 1] += 3; } for (int i = 0; i < nv; i++) of[i + 1] += of[i];
        for (int i = n - 1; i >= 0; i--) { int x = i < h ? i : i - h + H; for (int b = 0; b < 8; b++) for (int a = 0; a < 3; a++) nb[--of[vid[8 * x + b] + 1]] = 2 * vid[8 * x + (b ^ (1 << a))] + up(a, b >> a & 1, x); }
        /* now of[i+1] is the start of i */ ht[0] = 0; qv[K++] = 0;
        while (A < K) { int w0 = qv[A++]; if (ht[w0] < lo) lo = ht[w0]; if (ht[w0] > hi) hi = ht[w0]; int en = w0 + 2 <= nv ? of[w0 + 2] : 24 * n; for (int e = of[w0 + 1]; e < en; e++) { int w = nb[e] >> 1, hh = ht[w0] + ((nb[e] & 1) ? 1 : -1); if (ht[w] == 1 << 30) { ht[w] = hh; qv[K++] = w; } else if (ht[w] != hh) { puts("NOTIME"); return 6; } } }
        int Tm = hi - lo; double *sl = calloc(Tm + 3, sizeof(double)); for (int i = 0; i < n; i++) { int x = i < h ? i : i - h + H, b = 0; for (int a = 0; a < 3; a++) b |= (1 - ori[a][x]) << a; int h0 = ht[vid[8 * x + b]] - lo; for (int k = 0; k < 3; k++) sl[h0 + k] += 1.0 / 3; }
        printf("%d %d %.5f %.5f %.5f %d %.5f %.6f %.6f %.4f %.5f %.5f %.5f %d", n, nv, h1 / E, h2 / E, k2 / E, 2 * km, D / (3 * n), (m[0] - (m[1] + m[2]) / 2) / n, (m[1] - m[2]) * 0.8660254037844386 / n, dist, (double)acs / trs, (double)acp / trp, mu, Tm);
        for (int i = 0; i < Tm; i++) printf(" %.2f", sl[i]); puts(""); free(sl); fflush(stdout);
    }
}
