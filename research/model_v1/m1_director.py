"""
m1_director.py -- model_v1, stage S3d: the director model of the N = 3 rule, with one axis as time.

One director t in {0, 1, 2} per block; two neighbours along axis a cost J when they are equal and not a (S3: D = 4, so
J = 4 beta).  Time is axis 2.  Reference: the three-state Potts antiferromagnet (every equal pair costs J).

  python3 research/model_v1/m1_director.py exact       the step of time on small spaces
  python3 research/model_v1/m1_director.py scan        the transition and the ordered phase (needs gcc; about an hour)
  python3 research/model_v1/m1_director.py fit         exponents, and the tie at a fixed xi/L
  python3 research/model_v1/m1_director.py --tests
"""
import itertools
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.join(HERE, "cache", "director")


def cost(a, s, t, mode=0):
    return int(s == t and (mode == 1 or s != a))


def step(shape, J, mode=0):
    """Symmetric step of time on a periodic space of shape blocks: S^(1/2) V S^(1/2).  -> (states, matrix)"""
    cells = list(itertools.product(*[range(n) for n in shape]))
    pos = {c: i for i, c in enumerate(cells)}
    st = np.array(list(itertools.product(range(3), repeat=len(cells))))
    E = np.zeros(len(st))
    for c in cells:
        for a in range(2):
            d = tuple((c[k] + (k == a)) % shape[k] for k in range(2))
            E += (st[:, pos[c]] == st[:, pos[d]]) & ((mode == 1) | (st[:, pos[c]] != a))
    V = np.ones((1, 1))
    v = np.array([[np.exp(-J * cost(2, s, t, mode)) for t in range(3)] for s in range(3)])
    for _ in cells:
        V = np.kron(V, v)
    w = np.exp(-J * E / 2)
    return st, w[:, None] * V * w[None, :]


def simulate(mode, L, J, therm, meas, every, seed=1, ordered=0):
    src = os.path.join(HERE, "c", "director.c")
    if not os.path.exists(EXE) or os.path.getmtime(EXE) < os.path.getmtime(src):
        os.makedirs(os.path.dirname(EXE), exist_ok=True)
        subprocess.run(["gcc", "-O3", "-march=native", "-o", EXE, src, "-lm"], check=True)
    r = subprocess.run([EXE] + [str(x) for x in (mode, L, J, therm, meas, every, seed, ordered)], capture_output=True, text=True, check=True)
    return np.array(r.stdout.split(), float).reshape(-1, 9)


def analyse(x, L, blocks=20):
    """Means with jackknife errors: energy, specific heat, U = <|phi|^4>/<|phi|^2>^2, xi/L, chi, c6 = <cos 6 theta>
    (theta the angle of phi), tie = correlation at the smallest wave vector along the axis over across it, order |phi|."""
    V = L ** 3
    def f(y):
        m2 = y[:, 1] ** 2 + y[:, 2] ** 2
        th = np.arctan2(y[:, 2], y[:, 1])
        A, B = y[:, 3::2].mean(), y[:, 4::2].mean()
        chi, F = V * m2.mean(), A + B
        return np.array([y[:, 0].mean(), V * y[:, 0].var(), (m2 ** 2).mean() / m2.mean() ** 2,
                         np.sqrt(max(chi / F - 1, 0)) / (2 * np.sin(np.pi / L)) / L, chi, np.cos(6 * th).mean(), A / B, np.sqrt(m2).mean()])
    n = len(x) // blocks * blocks
    x = x[:n]
    full = f(x)
    keep = np.arange(n) // (n // blocks)
    jk = np.array([f(x[keep != b]) for b in range(blocks)])
    err = np.sqrt((blocks - 1) * ((jk - jk.mean(0)) ** 2).mean(0))
    return {k: (round(float(a), 5), round(float(b), 5)) for k, a, b in zip(("E", "C", "U", "xi_over_L", "chi", "c6", "tie", "order"), full, err)}


def scan(jobs, name=None, workers=2):
    """jobs: (mode, L, J, therm, meas, every, seed)"""
    def one(j):
        x = simulate(*j)
        return dict(model=["law", "potts"][j[0]], L=j[1], J=j[2], measurements=j[4], every=j[5], **analyse(x, j[1]))
    res = []
    with ThreadPoolExecutor(workers) as ex:
        for r in ex.map(one, jobs):
            res.append(r)
            print(json.dumps(r), flush=True)
            if name:
                json.dump(res, open(os.path.join(HERE, name), "w"), indent=1)
    return res


CRITICAL = [(0, L, J, 20000, m, e, 3) for L, m, e in ((8, 200000, 5), (12, 200000, 5), (16, 200000, 5), (24, 200000, 10), (32, 200000, 10), (48, 100000, 20))
            for J in (1.44, 1.445, 1.45, 1.455, 1.46)]
REFERENCE = [(1, L, 0.8156, 20000, m, e, 3) for L, m, e in ((8, 200000, 5), (16, 200000, 5), (32, 200000, 10))]
ORDERED = [(0, L, J, 40000, m, e, 3) for L, m, e in ((16, 100000, 5), (32, 60000, 20), (64, 20000, 40)) for J in (1.5, 1.55, 1.6, 1.7, 2.0)]


def run_fit():
    """Finite-size scaling of the law's critical runs: y(J, L) = y* + a u + b u^2 (+ c L^-w), u = (J - Jc) L^(1/nu), for U and
    xi/L together; chi = L^(2 - eta) (d + e u + f u^2).  And the tie read at one fixed xi/L for every L."""
    from scipy.optimize import least_squares
    rows = [r for r in json.load(open(os.path.join(HERE, "results_director_critical.json"))) if r["model"] == "law"]
    res = dict(fits=[], tie_at_fixed_xi_over_L=[])
    for lmin in (8, 12, 16, 24):
        for w in (None, 0.8) if lmin < 24 else (None,):
            R = [r for r in rows if r["L"] >= lmin]
            L, J = np.array([r["L"] for r in R], float), np.array([r["J"] for r in R])
            Y = {k: np.array([r[k] for r in R]) for k in ("U", "xi_over_L", "chi")}

            def resid(p):
                Jc, inu, eta = p[:3]
                u = (J - Jc) * L ** inu
                c = L ** -w if w else 0 * L
                mU = p[3] + p[4] * u + p[5] * u ** 2 + p[12] * c
                mX = p[6] + p[7] * u + p[8] * u ** 2 + p[13] * c
                mC = L ** (2 - eta) * (p[9] + p[10] * u + p[11] * u ** 2 + p[14] * c)
                out = [(mU - Y["U"][:, 0]) / Y["U"][:, 1], (mX - Y["xi_over_L"][:, 0]) / Y["xi_over_L"][:, 1], (mC - Y["chi"][:, 0]) / Y["chi"][:, 1]]
                return np.concatenate(out + ([] if w else [p[12:] * 1e3]))
            f = least_squares(resid, [1.444, 1.45, 0.05, 1.3, -0.1, 0, 0.5, 0.1, 0, 1.1, 0.2, 0, 0, 0, 0], x_scale=[.01, .1, .1] + [.1] * 12, max_nfev=5000)
            dof = 3 * len(R) - (15 if w else 12)
            chi2 = 2 * f.cost / dof
            e = np.sqrt(np.diag(np.linalg.pinv(f.jac.T @ f.jac)) * max(1, chi2))
            nu = 1 / f.x[1]
            res["fits"].append(dict(L_from=lmin, correction=w, Jc=[round(f.x[0], 5), round(e[0], 5)], nu=[round(nu, 4), round(e[1] * nu ** 2, 4)], eta=[round(f.x[2], 4), round(e[2], 4)],
                                    U_star=[round(f.x[3], 4), round(e[3], 4)], xi_over_L_star=[round(f.x[6], 4), round(e[6], 4)], chi2_per_dof=round(chi2, 2)))
            print(json.dumps(res["fits"][-1]))
    for x0 in (0.475, 0.5):
        for L in sorted({r["L"] for r in rows}):
            R = sorted((r for r in rows if r["L"] == L), key=lambda r: r["J"])
            x, t, et = (np.array([r[k][i] for r in R]) for k, i in (("xi_over_L", 0), ("tie", 0), ("tie", 1)))
            c, cov = np.polyfit(x - x0, t, 1, w=1 / et, cov="unscaled")
            res["tie_at_fixed_xi_over_L"].append(dict(xi_over_L=x0, L=L, tie=[round(float(c[1]), 3), round(float(cov[1, 1] ** 0.5), 3)]))
            print(res["tie_at_fixed_xi_over_L"][-1])
    json.dump(res, open(os.path.join(HERE, "results_director_fit.json"), "w"), indent=1)


def run_exact():
    res = []
    for shape in ((2, 2), (2, 3), (2, 4)):
        for J in (0.5, 1.0, 1.45, 2.0, 4.0):
            st, T = step(shape, J)
            if len(st) > 800:
                from scipy.sparse.linalg import eigsh
                e = np.concatenate([eigsh(T, 4, which="LA")[0], eigsh(T, 4, which="SA")[0]])
            else:
                e = np.linalg.eigvalsh(T)
            top = e.max()
            o = e[np.argsort(-abs(e))] / top
            res.append(dict(space=shape, J=J, states=len(st), symmetric=bool(np.allclose(T, T.T)), largest_eigenvalues=[round(float(v), 4) for v in o[:6]],
                            mass_from_second=round(float(-np.log(abs(o[1]))), 4)))
            print(json.dumps(res[-1]), flush=True)
    json.dump(res, open(os.path.join(HERE, "results_director_exact.json"), "w"), indent=1)


def tests():
    # exact energy on the 2 x 2 x 2 torus from the step of time
    for mode in (0, 1):
        J, h = 1.1, 1e-4
        Z = [np.trace(np.linalg.matrix_power(step((2, 2), J + d, mode)[1], 2)) for d in (h, -h)]
        ex = -(np.log(Z[0]) - np.log(Z[1])) / (2 * h) / 8
        x = simulate(mode, 2, J, 1000, 100000, 2)
        a = analyse(x, 2)["E"]
        assert abs(a[0] - ex) < 5 * a[1], (mode, a, ex)
    print("m1_director tests passed: the sampler gives the exact energy on the 2 x 2 x 2 torus for both models")


if __name__ == "__main__":
    if "--tests" in sys.argv:
        tests()
    elif "exact" in sys.argv:
        run_exact()
    elif "fit" in sys.argv:
        run_fit()
    elif "scan" in sys.argv:
        scan(REFERENCE + CRITICAL, "results_director_critical.json")
        scan(ORDERED, "results_director_ordered.json")
