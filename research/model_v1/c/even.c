/* even.c - directors on fluctuating closed spaces of cubes in which every edge joins an even number of cubes (stage S6).
 * Cubes 0..h-1 white, h..2h-1 black; p[c][x] is the cube across side c = 2*axis + 0/1.  See PLAN.md, S6.
 * usage: even start A B C lambda gamma J react therm meas every seed [t0 dump melt]
 *   start: torus | double (sides A B C; torus sides even).  react 1: directors and space together; 0: the space alone is
 *   brought to equilibrium (therm sweeps, J ignored), then frozen.  react 2: the space stays as started.   t0 1: ordered start
 * prints one line per measurement: V  h1 (share of edges k != 4)  h2 (mean (k/2-2)^2)  k2 (share k = 2)  kmax  D/3n  mx my  dist  acc */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define CAP 256
static int n, h, *p[6], V, *t, *mark, stamp, *q;
static uint64_t s[4];
static inline uint64_t rl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static uint64_t rn(void) { uint64_t r = rl(s[1] * 5, 7) * 9, u = s[1] << 17; s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= u; s[3] = rl(s[3], 45); return r; }
static double ru(void) { return (rn() >> 11) * 0x1.0p-53; }
static int ri(int m) { return (int)(((__uint128_t)rn() * (unsigned)m) >> 64); }
static void sd(uint64_t x) { for (int i = 0; i < 4; i++) { x += 0x9e3779b97f4a7c15ull; uint64_t z = x; z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull; z = (z ^ (z >> 27)) * 0x94d049bb133111ebull; s[i] = z ^ (z >> 31); } }
static inline int bad(int a, int b, int ax) { return a == b && a != ax; }
/* half length of the cycle (c,d) through white x; *at = position (in white cubes) of y on it, or -1 */
static int cyc(int c, int d, int x, int y, int *at) {
    int w = x, l = 0; *at = -1;
    do { if (w == y) *at = l; w = p[d][p[c][w]]; l++; } while (w != x);
    return l;
}
static int comp(int c, int d, int e, int x, int y) { /* same vertex? */
    int H = 0, T = 0, cs[3] = {c, d, e}; stamp++; mark[x] = stamp; q[T++] = x;
    while (H < T) { int u = q[H++]; for (int i = 0; i < 3; i++) { int v = p[cs[i]][u]; if (v == y) return 1; if (mark[v] != stamp) { mark[v] = stamp; q[T++] = v; } } }
    return x == y;
}
static int countV(void) { int c = 0; for (int b = 0; b < 8; b++) { int C[3] = {b & 1, 2 + (b >> 1 & 1), 4 + (b >> 2 & 1)}; stamp++;
    for (int x = 0; x < n; x++) if (mark[x] != stamp) { int H = 0, T = 0; c++; mark[x] = stamp; q[T++] = x;
        while (H < T) { int u = q[H++]; for (int i = 0; i < 3; i++) { int v = p[C[i]][u]; if (mark[v] != stamp) { mark[v] = stamp; q[T++] = v; } } } } } return c; }
static double lam, gam, J; static int react;
static double sq(int k) { double z = k - 2; return z * z; } /* k = half length */
static double Q(int j) { return j < CAP ? 1.0 / ((double)j * (j + 1)) : 0; }
static int move(void) {
    int c = ri(6), a = ri(h), ax = c / 2, y = 2 * ((ax + 1) % 3), z = 2 * ((ax + 2) % 3), d[4] = {y, z, y + 1, z + 1};
    int k = ri(4), w = a; double u0 = 1 - ru(); if (u0 * CAP < 1) return 0; int j = (int)(1 / u0); /* P(j) = 1/(j(j+1)): near faces first */
    for (int i = 0; i < j; i++) { w = p[d[k]][p[c][w]]; if (w == a) return 0; }
    int a2 = w, b = p[c][a], b2 = p[c][a2], m = 0, sh[4]; double dS = 0, fw = 0, bw = 0;
    for (int i = 0; i < 4; i++) { int at, at2, l = cyc(c, d[i], a, a2, &at); if (l > CAP) return 0;
        if (at >= 0) { sh[i] = 1; m++; fw += Q(at) + Q(l - at); dS += sq(at) + sq(l - at) - sq(l); }
        else { int l2 = cyc(c, d[i], a2, a, &at2); sh[i] = 0; if (l + l2 > CAP) return 0; bw += Q(l) + Q(l2); dS += sq(l + l2) - sq(l) - sq(l2); } }
    if (m == 4 || (m == 2 && sh[0] == sh[2])) return 0;
    double e = lam * (m == 1 ? -2 : m == 3 ? 2 : 0) - gam * dS;
    if (react == 1) e -= J * (bad(t[a], t[b2], ax) + bad(t[a2], t[b], ax) - bad(t[a], t[b], ax) - bad(t[a2], t[b2], ax));
    if (ru() * fw >= exp(e) * bw) return 0;
    for (int i = 0; i < 4; i++) if (!sh[i] && !sh[(i + 1) % 4] && comp(c, d[i], d[(i + 1) % 4], a, a2)) return 0;
    p[c][a] = b2; p[c][b2] = a; p[c][a2] = b; p[c][b] = a2; V += m == 1 ? -2 : m == 3 ? 2 : 0; return 1;
}
static double w1[7];
static void heat(void) { for (int i = 0; i < n; i++) { int x = ri(n), k[3] = {0, 0, 0}; for (int c = 0; c < 6; c++) { int u = t[p[c][x]]; if (u != c / 2) k[u]++; }
    double a = w1[k[0]], b = a + w1[k[1]], z = b + w1[k[2]], r = ru() * z; t[x] = r < a ? 0 : r < b ? 1 : 2; } }
static int id(int x, int y, int z, int A, int B) { return x + A * (y + B * z); }
int main(int g, char **v) {
    if (g < 13) return 1;
    int dbl = !strcmp(v[1], "double"), A = atoi(v[2]), B = atoi(v[3]), C = atoi(v[4]); lam = atof(v[5]); gam = atof(v[6]); J = atof(v[7]); react = atoi(v[8]);
    long th = atol(v[9]), me = atol(v[10]), ev = atol(v[11]); sd(atoll(v[12])); int t0 = g > 13 ? atoi(v[13]) : 0, dump = g > 14 && atoi(v[14]); long melt = g > 15 ? atol(v[15]) : 0; /* melt: first so many sweeps at lambda = gamma = 0 */
    n = A * B * C * (dbl ? 2 : 1); h = n / 2; for (int c = 0; c < 6; c++) p[c] = malloc(n * sizeof(int));
    t = malloc(n * sizeof(int)); mark = calloc(n, sizeof(int)); q = malloc(n * sizeof(int)); int *nm = malloc(n * sizeof(int)), W = 0, Bk = h;
    int S[3] = {A, B, C};
    for (int o = 0; o <= dbl; o++) for (int z = 0; z < C; z++) for (int y = 0; y < B; y++) for (int x = 0; x < A; x++) nm[id(x, y, z, A, B) + o * A * B * C] = (x + y + z + o) & 1 ? Bk++ : W++;
    for (int o = 0; o <= dbl; o++) for (int z = 0; z < C; z++) for (int y = 0; y < B; y++) for (int x = 0; x < A; x++) { int me_ = nm[id(x, y, z, A, B) + o * A * B * C];
        for (int c = 0; c < 6; c++) { int X[3] = {x, y, z}, a = c / 2, o2 = o, up = (X[a] & 1) ^ (c & 1); /* side c sits up or down by reflection */
            X[a] += up ? 1 : -1; if (X[a] < 0 || X[a] >= S[a]) { if (dbl) { X[a] -= up ? 1 : -1; o2 = 1 - o; } else X[a] = (X[a] + S[a]) % S[a]; }
            p[c][me_] = nm[id(X[0], X[1], X[2], A, B) + o2 * A * B * C]; } }
    for (int x = 0; x < n; x++) t[x] = t0 ? (x < h ? 0 : 1) : ri(3);
    for (int i = 0; i < 7; i++) w1[i] = exp(-J * i);
    V = countV(); long acc = 0, tr = 0;
    { double l0 = lam, g0 = gam; lam = gam = 0; for (long i = 0; i < melt * 3 * n; i++) move(); lam = l0; gam = g0; }
    for (long it = -th; it < me; it++) {
        if (react == 1 || (react == 0 && it < 0)) { for (int i = 0; i < 3 * n; i++) { acc += move(); tr++; } }
        if (react != 0 || it >= 0) heat();
        if (it < 0 || it % ev) continue;
        if (dump) { for (int c = 0; c < 6; c++) for (int x = 0; x < h; x++) printf("%d ", p[c][x] - h); for (int x = 0; x < n; x++) printf("%d ", t[x]); puts(""); continue; }
        double E = 0, h1 = 0, h2 = 0, k2 = 0; int km = 0; /* every edge once: weight 1/length over its white cubes */
        for (int c = 0; c < 6; c++) for (int d = c + 1; d < 6; d++) if (d / 2 != c / 2) { stamp++; for (int x = 0; x < h; x++) if (mark[x] != stamp) { int w = x, l = 0; do { mark[w] = stamp; w = p[d][p[c][w]]; l++; } while (w != x);
            E++; h1 += l != 2; h2 += sq(l); k2 += l == 1; if (l > km) km = l; } }
        double D = 0, m[3] = {0, 0, 0}; for (int c = 0; c < 6; c++) for (int x = 0; x < h; x++) D += bad(t[x], t[p[c][x]], c / 2);
        for (int x = 0; x < n; x++) m[t[x]] += x < h ? 1 : -1;
        double dist = 0; for (int r = 0; r < 4; r++) { int x = ri(n), H = 0, T = 0; long sum = 0; stamp++; mark[x] = stamp; q[T++] = x; int *lv = nm; lv[x] = 0; while (H < T) { int u = q[H++]; sum += lv[u]; for (int c = 0; c < 6; c++) { int y = p[c][u]; if (mark[y] != stamp) { mark[y] = stamp; lv[y] = lv[u] + 1; q[T++] = y; } } } if (T != n) { puts("DISCONNECTED"); return 2; } dist += (double)sum / n / 4; }
        printf("%d %.5f %.5f %.5f %d %.5f %.6f %.6f %.4f %.5f\n", V, h1 / E, h2 / E, k2 / E, 2 * km, D / (3 * n), (m[0] - (m[1] + m[2]) / 2) / n, (m[1] - m[2]) * 0.8660254037844386 / n, dist, tr ? (double)acc / tr : 0.);
        if ((int)E != V + 2 * n) { puts("EULER"); return 3; }
        fflush(stdout);
    }
    if (countV() != V) { puts("VCOUNT"); return 4; }
}
