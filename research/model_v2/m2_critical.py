"""
m2_critical.py -- model_v2, stage T3b: where and how the directors order when every side is closed.

Reads the series of m2_closed.py --run crit (cache/crit_*.npz), reweights them in J at fixed mean volume and prints crossings, slopes and histograms.
  python3 research/model_v2/m2_critical.py [--tall]       results_critical.json, results_critical_tall.json (n0 = 4 L)
"""
import glob
import json
import os
import re

import numpy as np

import m2_towers as T

CACHE = os.path.join(T.HERE, "cache")
NB = 20


def load(shape=2):
    """{L: [run]} with n0 = shape * L."""
    out = {}
    for f in sorted(glob.glob(os.path.join(CACHE, "crit_*.npz"))):
        L, n0, J, seed, o = re.match(r"crit_(\d+)_(\d+)_([\d.]+)_(\d+)_(\d+)", os.path.basename(f)).groups()
        z = np.load(f)
        if int(n0) == shape * int(L):
            r = {k: z[k] for k in z.files}
            r.update(L=int(L), n0=int(n0), J=float(J), seed=int(seed), o=int(o), b=np.arange(len(z["V"])) * NB // len(z["V"]))
            out.setdefault(int(L), []).append(r)
    return out


def weights(r, J):
    """Weights that take a run to J, with a shift of mu that keeps its mean volume."""
    V0, V, D = r["L"] ** 2 * r["n0"], r["V"] - r["V"].mean(), r["D"] - r["D"].mean()
    a = 0.
    for _ in range(30):
        x = -(J - r["J"]) * D + a * V
        w = np.exp(x - x.max())
        w /= w.sum()
        v = (w * r["V"]).sum()
        s = (w * (r["V"] - v) ** 2).sum()
        if abs(v - V0) < 1e-6 * V0:
            break
        a += np.clip((V0 - v) / s, -.05, .05)
    return w


def sums(r, J):
    """Weighted sums of m^2, m^4, F / V, D / V in every block."""
    w = weights(r, J)
    m2 = (r["M"][:, 2] / r["V"]) ** 2
    X = np.stack([np.ones(len(m2)), m2, m2 ** 2, r["F"] / r["V"] ** 2, r["D"] / r["V"]], 1) * w[:, None]
    return np.array([X[r["b"] == i].sum(0) for i in range(NB)]), 1 / (w ** 2).sum() / len(w)


def values(S, L):
    """xi / L, U, L^2-free chi / V, D from summed blocks."""
    n, m2, m4, F, D = S
    return np.array([np.sqrt(max(m2 / F - 1, 1e-9)) / (2 * np.sin(np.pi / L)) / L, m4 * n / m2 ** 2, m2 / n, D / n])


def curve(runs, Js):
    """Values and block jackknife copies at each J, from the runs whose weights still cover it, weighted by their effective length."""
    L, V, K = runs[0]["L"], [], []
    for J in Js:
        parts = []
        for r in runs:
            s, eff = sums(r, J)
            if eff > .1:
                parts.append((s, eff * len(r["V"])))
        if not parts:
            V.append([np.nan] * 4); K.append([[np.nan] * 4] * NB); continue
        tot = sum(s * e for s, e in parts)
        V.append(values(tot.sum(0), L))
        K.append([values(tot.sum(0) - tot[i], L) for i in range(NB)])
    return np.array(V), np.array(K).transpose(1, 0, 2)


def crossing(Js, a, b):
    d = b - a
    i = np.nonzero((d[:-1] < 0) & (d[1:] >= 0))[0] if np.nanmean(np.diff(d)) > 0 else np.nonzero((d[:-1] > 0) & (d[1:] <= 0))[0]
    if not len(i):
        return np.nan, np.nan, np.nan, np.nan
    i = i[len(i) // 2]
    t = d[i] / (d[i] - d[i + 1])
    h = Js[1] - Js[0]
    lo, hi = max(i - 4, 0), min(i + 5, len(Js) - 1)
    sa, sb = (a[hi] - a[lo]) / (h * (hi - lo)), (b[hi] - b[lo]) / (h * (hi - lo))
    return Js[i] + t * h, a[i] + t * (a[i + 1] - a[i]), sa, sb


def scaling(runs, q, Lmin, free=True, nu=.63):
    """Least squares for value = a0 + a1 x + a2 x^2, x = (J - Jc) L^(1/nu), from the runs themselves (not reweighted).  Returns [Jc, 1/nu, a0], errors, chi2 per degree."""
    from scipy.optimize import least_squares
    P = []
    for L, rs in runs.items():
        if L >= Lmin:
            for r in rs:
                s = sums(r, r["J"])[0]
                k = np.array([values(s.sum(0) - s[i], L)[q] for i in range(NB)])
                P.append((L, r["J"], values(s.sum(0), L)[q], np.sqrt((NB - 1) * k.var())))
    L, J, y, e = np.array(P).T
    f = lambda p: (p[2] + p[3] * (x := (J - p[0]) * L ** (p[1] if free else 1 / nu) / 20) + p[4] * x ** 2 - y) / e
    o = least_squares(f, [2.84, 1.5, y.mean(), .5 if q == 0 else -1, 0], x_scale=[.01, .1, .1, 1, 1])
    dof = len(y) - (5 if free else 4)
    c2 = (o.fun ** 2).sum() / dof
    g = o.jac if free else np.delete(o.jac, 1, 1)
    sd = np.sqrt(np.diag(np.linalg.inv(g.T @ g)) * max(1, c2))
    sd = sd if free else np.insert(sd, 1, 0)
    return o.x[:3], sd[:3], c2, len(y)


def peaks(x, bins=24):
    """Depth of the deepest dip between two maxima of the histogram of x, as a share of the lower maximum, with its standard error from blocks (0: one peak)."""
    def dip(y):
        h = np.histogram(y, bins, (x.min(), x.max()))[0].astype(float)
        h = np.convolve(h, [.25, .5, .25], "same")
        return max(max(0, 1 - h[i] / min(h[:i + 1].max(), h[i:].max())) if min(h[:i + 1].max(), h[i:].max()) > .2 * h.max() else 0 for i in range(1, bins - 1))
    return dip(x)


def main(shape=2):
    runs = load(shape)
    Js = np.arange(2.5, 3.1001, .01)
    C = {L: curve(r, Js) for L, r in runs.items()}
    res = {"runs": [], "cross": []}
    for L in sorted(runs):
        for r in runs[L]:
            m = r["M"][:, 2] / r["V"]
            d = r["D"] / r["V"]
            h = [float((m[i] ** 2).mean()) for i in np.array_split(np.arange(len(m)), 2)]
            res["runs"].append({"L": L, "J": r["J"], "o": r["o"], "seed": r["seed"], "n": len(m), "V": float(r["V"].mean() / (L * L * r["n0"])), "tau": T.tau(m ** 2), "tau_lapse": T.tau(r["A"][:, 0]),
                                "across": float(r["k"].sum() / r["V"].sum() / 2), "m2_halves": h, "D": float(d.mean()), "D_sd_sqrtV": float(d.std() * r["V"].mean() ** .5),
                                "kappa": [float(x) for x in 1 / r["A"].mean(0)[:4]]})
            print("L %d J %.2f start %d: V %.3f tau %.0f of %d, <m2> halves %.4f %.4f, across %.3f, D %.5f, sd(D) V^1/2 %.3f, kappa %s" %
                  (L, r["J"], r["o"], res["runs"][-1]["V"], res["runs"][-1]["tau"], len(m), *h, res["runs"][-1]["across"], d.mean(), res["runs"][-1]["D_sd_sqrtV"], np.round(1 / r["A"].mean(0)[:4], 3)))
    Ls = sorted(runs)
    for a in Ls:
        for b in Ls:
            if b in (2 * a, 1.5 * a) or (a, b) == (24, 32):
                for q, name in ((0, "xi/L"), (1, "U")):
                    f = lambda A, B: crossing(Js, A[:, q], B[:, q])
                    v = f(C[a][0], C[b][0])
                    k = np.array([f(x, C[b][0]) for x in C[a][1]]), np.array([f(C[a][0], x) for x in C[b][1]])
                    nu = lambda c: np.log(c[..., 3] / c[..., 2]) / np.log(b / a)
                    e = lambda g: np.sqrt(sum((NB - 1) * np.nanmean((g(x) - np.nanmean(g(x))) ** 2) for x in k))
                    row = {"pair": [a, b], "what": name, "J": [v[0], e(lambda c: c[:, 0])], "value": [v[1], e(lambda c: c[:, 1])], "1/nu": [float(nu(np.array(v))), e(nu)], "lost": int(sum(np.isnan(x[:, 0]).sum() for x in k))}
                    res["cross"].append(row)
                    print("%-4s %2d x %2d: J %.3f(%.3f) value %.3f(%.3f) 1/nu %.2f(%.2f)  copies without a crossing %d of %d" % (name, a, b, *row["J"], *row["value"], *row["1/nu"], row["lost"], 2 * NB))
    res["fits"] = []
    for q, name in ((0, "xi/L"), (1, "U")):
        for Lmin in (8, 12, 16):
            for free in (True, False):
                if sum(len(r) for L, r in runs.items() if L >= Lmin) < 7:
                    continue
                v, e, c2, k = scaling(runs, q, Lmin, free)
                res["fits"].append({"what": name, "Lmin": Lmin, "free": free, "Jc": [v[0], e[0]], "1/nu": [v[1] if free else 1 / .63, e[1]], "value": [v[2], e[2]], "chi2": c2})
                print("%-4s L >= %2d %s: Jc %.4f(%.4f) 1/nu %.2f(%.2f) value %.3f(%.3f) chi2 per degree %.2f, %d runs" % (name, Lmin, "free " if free else "Ising", v[0], e[0], res["fits"][-1]["1/nu"][0], e[1], v[2], e[2], c2, k))
    for L in Ls:
        r = min(runs[L], key=lambda r: abs(r["J"] - 2.84))
        d = r["D"] / r["V"]
        res.setdefault("dip", {})[L] = [peaks(d), float(((d - d.mean()) ** 4).mean() / d.var() ** 2)]
        print("L %d at J %.2f: dip in the histogram of D per cube %.2f, its kurtosis %.2f (3 for one normal peak, 1 for two sharp ones)" % (L, r["J"], *res["dip"][L]))
    res["Js"] = Js.tolist()
    res["curves"] = {L: {"value": C[L][0].tolist(), "err": np.sqrt((NB - 1) * C[L][1].var(0)).tolist()} for L in Ls}
    json.dump(res, open(os.path.join(T.HERE, "results_critical%s.json" % ("" if shape == 2 else "_tall")), "w"), default=float)
    return res, runs


if __name__ == "__main__":
    import sys
    main(4 if "--tall" in sys.argv else 2)
