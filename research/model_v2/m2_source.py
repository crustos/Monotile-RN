"""
m2_source.py -- model_v2, stage T4: a disc of other coupling, and the lapse around it (PLAN.md, Section 8).

  python3 research/model_v2/m2_source.py --run uniform | disc      results_source.json, resumes
  python3 research/model_v2/m2_source.py                           the comparison
"""
import json
import os
import sys

import m2_closed as K
import m2_towers as T
import numpy as np

OUT = os.path.join(T.HERE, "results_source.json")
HERE = T.HERE


def disc(L, c=None):
    c = L // 2 if c is None else c
    y, x = np.mgrid[:L, :L]
    return ((x - c) ** 2 + (y - c) ** 2 <= 5)


def point(L, n0, J, dJ, therm, nmeas, every, seed):
    """Mean layers of every tower in 20 blocks, mean violated bonds of every tower, and the stiffness of each wave shell."""
    r = T.simulate(L, L, n0, (J + dJ * disc(L)).ravel(), 1., therm, nmeas, every, seed=seed, mu=T.right_mu(J, 1., code="closed"), code="closed")
    qs, A = T.shells(r["n"])
    v, e = T.jack(lambda m: A[m].mean(0), nmeas)
    return {"V": float(r["V"].mean() / (L * L * n0)), "blocks": [b.mean(0).round(5).tolist() for b in np.array_split(r["n"], 20)], "u": r["u"].mean(0).round(5).tolist(),
            "D": float(r["D"].sum() / r["V"].sum()), "q2": qs.tolist(), "inv": [v.tolist(), e.tolist()], "tau_lapse": T.tau(A[:, 0]), "tau_disc": T.tau(r["n"][:, disc(L)].mean(1))}


def density():
    """ln D(J) in the uniform runs at the largest boxes, for interpolation: {J: D}."""
    d = {r["job"][2]: r["D"][0] for r in json.load(open(os.path.join(HERE, "results_closed.json")))["scan"] if r["job"][0] == 16}
    for f in ("results_critical_tall.json",):
        d.update({r["J"]: r["D"] for r in json.load(open(os.path.join(HERE, f)))["runs"] if r["L"] == 24})
    x = np.array(sorted(j for j in d if j <= 4))
    return x, np.array([d[j] for j in x])


def energy(J, dJ):
    """g(J + dJ) - g(J) for a layer: the integral of D."""
    x, D = density()
    t = np.linspace(J, J + dJ, 201)
    y = np.exp(np.interp(t, x, np.log(D)))
    return float(np.trapezoid(y, t) if hasattr(np, "trapezoid") else np.trapz(y, t))


def stiffness(U, J):
    """k0, c, b of kappa(q) = k0 + c / (n0 q^2) + b q^2 from the uniform runs at J (first 8 shells), with the covariance."""
    X, y, w = [], [], []
    for r in U:
        if r["job"][2] == J:
            for q, v, e in list(zip(r["q2"], *r["inv"]))[:8]:
                X.append([1, 1 / (r["job"][1] * q), q]); y.append(1 / v); w.append(v * v / e)
    X, y, w = np.array(X), np.array(y), np.array(w)
    C = np.linalg.inv((X * w[:, None] ** 2).T @ X)
    p = C @ (X.T @ (w ** 2 * y))
    x2 = ((y - X @ p) ** 2 * w ** 2).sum() / (len(y) - 3)
    return p, C * max(1, x2), x2


def predict(L, n0, e, p):
    """N - 1 on the lattice from a disc whose layers cost e more."""
    w = 2 - 2 * np.cos(2 * np.pi * np.arange(L) / L)
    q2 = w[:, None] + w[None]
    q2[0, 0] = 1
    E = np.fft.fft2(e * disc(L))
    E[0, 0] = 0
    return -np.fft.ifft2(E / (p[0] * q2 + p[1] / n0 + p[2] * q2 ** 2)).real


def slope(y, x, m):
    """Slope of y on x over the towers m.  Both have mean zero over the box, so over a part the means are kept: no constant is fitted."""
    return (y[m] * x[m]).sum() / (x[m] ** 2).sum()


def main():
    R = json.load(open(OUT))
    R["uniform"] += R.get("uniform2", [])
    R["disc"] += R.get("disc2", [])
    res = {}
    for L, n0, J, d in sorted({tuple(r["job"][:3]) + (abs(r["job"][3]),) for r in R["disc"]}, key=lambda a: (a[2], a[1])):
        p, C, x2 = stiffness(R["uniform"], J)
        D = disc(L)
        print("J = %g, n0 = %d, dJ = +-%g: kappa k0 %.3f(%.3f) c %.2f(%.2f) b %.3f, chi2 per degree %.2f" % (J, n0, d, p[0], C[0, 0] ** .5, p[1], C[1, 1] ** .5, p[2], x2))
        N, P = {}, {}
        for s in (1, -1):
            runs = [r for r in R["disc"] if r["job"][:4] == [L, n0, J, s * d]]
            n = np.array([r["blocks"] for r in runs])                                  # run, block, y, x
            N[s] = n.mean(1) / n.mean((1, 2, 3))[:, None, None] - 1                    # one map for each run
            P[s] = predict(L, n0, energy(J, s * d), p)
        k = min(len(N[1]), len(N[-1]))
        N[0], P[0] = (N[1][:k] - N[-1][:k]) / 2, (P[1] - P[-1]) / 2
        rg = np.random.default_rng(1)
        for s, name in ((1, "+dJ"), (-1, "-dJ"), (0, "odd")):
            row = {}
            for part, m in (("disc", D), ("outside", ~D)):
                a = np.array([slope(y, P[s], m) for y in N[s]])
                pe = np.std([slope(predict(L, n0, 1., p), predict(L, n0, 1., q), m) for q in rg.multivariate_normal(p, C, 200)])      # from the error of the stiffness
                row[part] = [a.mean(), a.std(ddof=1) / len(a) ** .5, float(pe)]
            row["centre"] = [float(N[s][:, D].mean()), float(P[s][D].mean())]
            res.setdefault("%g_%d_%g" % (J, n0, d), {})[name] = row
            print("   %s: N - 1 in the disc %.4f, predicted %.4f;  A disc %.3f(%.3f)[%.3f]  outside %.3f(%.3f)[%.3f]   by run, outside: %s" %
                  (name, *row["centre"], *row["disc"], *row["outside"], np.round([slope(y, P[s], ~D) for y in N[s]], 2)))
        y, x = np.mgrid[:L, :L] - L // 2
        r2 = x ** 2 + y ** 2
        rings = [(0, 1), (1, 5), (5, 10), (10, 20), (20, 36), (36, 64), (64, 200)]
        prof = [[float(np.sqrt(r2[m].mean())), float(N[0][:, m].mean()), float(N[0][:, m].mean(1).std(ddof=1) / k ** .5), float(P[0][m].mean())] for a, b in rings for m in [(r2 > a) & (r2 <= b) if a else r2 <= b]]
        res["%g_%d_%g" % (J, n0, d)]["profile"] = prof
        print("   odd part by distance (r, measured, error, predicted):", " ".join("%.1f: %.4f(%.4f) %.4f;" % tuple(q) for q in prof))
    json.dump(res, open(os.path.join(HERE, "results_source_fit.json"), "w"), default=float)


RUNS = {"uniform": [(8, n0, J, 0., 2000, 15000, 2, 1) for J in (1.5, 2.8) for n0 in (32, 64)] + [(16, 64, J, 0., 2000, 12000, 2, s) for J in (1.5, 2.8) for s in (1, 2)],
        "uniform2": [(8, n0, J, 0., 2000, 15000, 2, s) for J in (1.5, 2.8) for s in (2, 3, 4, 5, 6) for n0 in (32, 64)],
        "disc2": [(16, 64, 1.5, d, 3000, 12000, 2, s) for s in (4, 5, 6, 7) for d in (.12, -.12)],
        "disc": [(16, 64, 1.5, d, 3000, 12000, 2, s) for s in (1, 2, 3) for d in (.12, -.12)] + [(16, 64, 2.8, d, 3000, 12000, 2, s) for s in (1, 2, 3, 4) for d in (.3, -.3)]
        + [(16, 128, 1.5, d, 4000, 12000, 2, s) for s in (1, 2, 3) for d in (.12, -.12)]}


if __name__ == "__main__":
    if "--run" in sys.argv:
        name = sys.argv[sys.argv.index("--run") + 1]
        T.OUT, T.POINT = OUT, point
        T.lib("closed")
        for r in T.many(name, RUNS[name]):
            print(r["job"], r["sec"], "s", flush=True)
    else:
        main()
