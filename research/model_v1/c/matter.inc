/* matter.inc -- model_v1, stage S5d: directors on the slices of causal.c (toymodel_v16 of spectre-monotile-py), inserted into it by m1_react.py.
   NC copies of one director per cube on every slice, slices not coupled; cost MJ for a square whose two directors, carried across, agree and
   lie in it.  A geometry update that replaces cubes R by cubes C is accepted with the extra factor prod over copies of Z(C) / Z(R), the
   sums over all directors of those cubes with everything else fixed, and C then gets directors drawn from that sum.
   Every cube's sum carries a factor 1/3, so that at J = 0 matter leaves the geometry alone (without it, 3^N is a push on the volume). */
static int NC = 0, MNAIVE = 0, MSPIN = 5; static double MJ = 0, MB[64];
typedef struct { int n, li[8]; double w[NCMAX][8][3]; int nl; int a[32], b[32]; signed char p[32][3]; } Region;   /* p[l][q]: state of b forbidden by state q of a, or -1 */
static void mt_link(const Slice *s, int li, int f, int *lj, signed char *p) {      /* across face f of cube li: the neighbour, and own axis -> its axis (-1: the normal) */
    const int *lab = s->lab[li]; int q[4] = {lab[CF[f][0]], lab[CF[f][1]], lab[CF[f][2]], lab[CF[f][3]]}, c0, c1; sq_pair(s, q, &c0, &c1);
    int o = c0 == s->ids[li] ? c1 : c0; *lj = (int)s->cub.t[hm_find(&s->cub, (uint64_t)o, 0)].v; const int *l2 = s->lab[*lj];
    int i0 = -1, b0 = CF[f][0]; for (int i = 0; i < 8; i++) if (l2[i] == lab[b0]) i0 = i;
    for (int k = 0; k < 3; k++) { if (k == CF_AX[f]) { p[k] = -1; continue; } int v = lab[b0 ^ (1 << k)]; for (int i = 0; i < 8; i++) if (l2[i] == v) p[k] = (signed char)(((i ^ i0) >> 1)); }
}
static void mt_region(const Slice *s, const int *ids, int n, Region *R) {
    R->n = n; R->nl = 0; int in[8];
    for (int i = 0; i < n; i++) in[i] = R->li[i] = (int)s->cub.t[hm_find(&s->cub, (uint64_t)ids[i], 0)].v;
    for (int c = 0; c < NC; c++) for (int i = 0; i < n; i++) for (int q = 0; q < 3; q++) R->w[c][i][q] = 1;
    for (int i = 0; i < n; i++) for (int f = 0; f < 6; f++) {
        int lj; signed char p[3]; mt_link(s, in[i], f, &lj, p); int j = -1; for (int k = 0; k < n; k++) if (in[k] == lj) j = k;
        if (j < 0) { for (int c = 0; c < NC; c++) for (int q = 0; q < 3; q++) if (p[q] >= 0 && s->q[lj][c] == p[q]) R->w[c][i][q] *= MB[1]; }
        else if (j > i) { R->a[R->nl] = i; R->b[R->nl] = j; memcpy(R->p[R->nl], p, 3); R->nl++; }
    }
}
static double mt_sum(const Region *R, int c, unsigned char *out) {      /* out: also draw a setting */
    int n = R->n; static double W[9][2187]; long N = 1; W[0][0] = 1;        /* W[k][x]: weight of the setting x of the first k cubes */
    for (int k = 0; k < n; k++) {
        double z[3]; int la[8], nla = 0; for (int l = 0; l < R->nl; l++) if (R->b[l] == k) la[nla++] = l;
        for (long x = 0; x < N; x++) {
            for (int q = 0; q < 3; q++) z[q] = W[k][x] * R->w[c][k][q];
            for (int m = 0; m < nla; m++) { int l = la[m]; long y = x; for (int i = 0; i < R->a[l]; i++) y /= 3; int f = R->p[l][y % 3]; if (f >= 0) z[f] *= MB[1]; }
            for (int q = 0; q < 3; q++) W[k + 1][x + q * N] = z[q];
        }
        N *= 3;
    }
    double Z = 0; for (long x = 0; x < N; x++) Z += W[n][x];
    if (out) { double r = runif() * Z; long x = 0; for (; x < N - 1; x++) { r -= W[n][x]; if (r < 0) break; } while (W[n][x] == 0) x--; for (int i = 0; i < n; i++) { out[i] = (unsigned char)(x % 3); x /= 3; } }
    return Z;
}
static Region MR0, MR1; static unsigned char MSAVE[8][NCMAX]; static int MSID[8], MSN; static double MLZ0;
static double mt_weight(const Slice *s, const int *ids, int n) {        /* naive mode: weight of the present setting instead of the sum */
    double e = 1; for (int i = 0; i < n; i++) { int li = (int)s->cub.t[hm_find(&s->cub, (uint64_t)ids[i], 0)].v;
        for (int f = 0; f < 6; f++) { int lj; signed char p[3]; mt_link(s, li, f, &lj, p); int in = 0; for (int k = 0; k < n; k++) in |= s->ids[lj] == ids[k] && k < i; if (in) continue;
            for (int c = 0; c < NC; c++) if (p[s->q[li][c]] == s->q[lj][c]) e *= MB[1]; } }
    return e; }
static void mt_before(const Slice *s, const int *ids, int n) {
    if (!NC) return;
    MSN = 0; for (int i = 0; i < n; i++) { long j = hm_find(&s->cub, (uint64_t)ids[i], 0); if (j < 0) { MSN = 0; return; } MSID[i] = ids[i]; memcpy(MSAVE[i], s->q[s->cub.t[j].v], NCMAX); MSN = i + 1; }
    if (MNAIVE) { MLZ0 = log(mt_weight(s, ids, n)); return; }
    mt_region(s, ids, n, &MR0); MLZ0 = 0; for (int c = 0; c < NC; c++) MLZ0 += log(mt_sum(&MR0, c, 0));
}
static double mt_after(Slice *s, const int *ids, int n) {
    if (!NC) return 0;
    if (MNAIVE) { for (int i = 0; i < n; i++) { int li = (int)s->cub.t[hm_find(&s->cub, (uint64_t)ids[i], 0)].v; for (int c = 0; c < NC; c++) s->q[li][c] = (unsigned char)rint_(3); }
        return log(mt_weight(s, ids, n)) - MLZ0; }
    mt_region(s, ids, n, &MR1); double z = 0; for (int c = 0; c < NC; c++) z += log(mt_sum(&MR1, c, 0)); return z - MLZ0 - NC * (n - MSN) * log(3.0);
}
static void mt_accept(Slice *s) { if (!NC || MNAIVE) return; unsigned char o[8]; for (int c = 0; c < NC; c++) { mt_sum(&MR1, c, o); for (int i = 0; i < MR1.n; i++) s->q[MR1.li[i]][c] = o[i]; } }
static void mt_restore(Slice *s) { if (NC) for (int i = 0; i < MSN; i++) { long j = hm_find(&s->cub, (uint64_t)MSID[i], 0); if (j >= 0) memcpy(s->q[s->cub.t[j].v], MSAVE[i], NCMAX); } }
static void mt_spin(Slice *s) {      /* heat bath of one random cube, all copies */
    int li = rint_(s->n); double w[NCMAX][3]; for (int c = 0; c < NC; c++) w[c][0] = w[c][1] = w[c][2] = 1;
    for (int f = 0; f < 6; f++) { int lj; signed char p[3]; mt_link(s, li, f, &lj, p); for (int q = 0; q < 3; q++) if (p[q] >= 0) for (int c = 0; c < NC; c++) if (s->q[lj][c] == p[q]) w[c][q] *= MB[1]; }
    for (int c = 0; c < NC; c++) { double r = runif() * (w[c][0] + w[c][1] + w[c][2]); s->q[li][c] = (unsigned char)(r < w[c][0] ? 0 : r < w[c][0] + w[c][1] ? 1 : 2); }
}
static void mt_print(const Slice *K, int T) {      /* "Y slice N edges odd sum(k-4)^2 bad-squares/copy  N*overlap^2 of copies 0,1 (or -1)"; slices of 60 cubes or more */
    for (int t = 0; t < T; t++) { const Slice *s = &K[t]; if (s->n < 60) continue;
        long odd = 0; for (size_t j = 0; j < s->ed.cap; j++) if (s->ed.t[j].st == 1) odd += s->ed.t[j].v & 1;
        double bad = 0; for (int i = 0; i < s->n; i++) for (int f = 0; f < 6; f++) { int lj; signed char p[3]; if (!NC) break; mt_link(s, i, f, &lj, p); for (int c = 0; c < NC; c++) bad += p[s->q[i][c]] == s->q[lj][c]; }
        double ov = -1; if (NC > 1) { ov = 0; int np = 0; for (int c = 0; c + 1 < NC; c += 2) { double q[4] = {0}; for (int i = 0; i < s->n; i++) { double x = 2 * M_PI * s->q[i][c] / 3, y = 2 * M_PI * s->q[i][c + 1] / 3; q[0] += cos(x) * cos(y); q[1] += cos(x) * sin(y); q[2] += sin(x) * cos(y); q[3] += sin(x) * sin(y); }
            ov += (q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]) / s->n; np++; } ov /= np; }
        printf("Y %d %d %ld %ld %ld %.4f %.4f\n", t, s->n, (long)s->ed.full, odd, s->h2, NC ? bad / 2 / NC : 0.0, ov); }
}
