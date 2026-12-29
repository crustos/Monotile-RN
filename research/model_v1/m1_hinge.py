"""
m1_hinge.py -- model_v1, stage S5a: what a hinge costs the director model, and whether two hinges feel each other.

n sheets of a torus joined crosswise along a slit of width r: two hinges of deficit -360 (n - 1) degrees, at distance r.
F(r) = -ln Z(r) + ln Z(0), per unit length of hinge.  The step from r to r + 1 re-joins one column of links and is
integrated over its weight lam (4 Gauss points): f(r) = F(r+1) - F(r) = integral of J <E_crossed - E_straight> d lam.
For n = 2 and time across the slit, F is the Renyi-2 entropy of a strip of width r.

  python3 research/model_v1/m1_hinge.py run         (needs gcc; hours)
  python3 research/model_v1/m1_hinge.py ordered     the hinge against the ordered states (needs gcc)
  python3 research/model_v1/m1_hinge.py --tests
"""
import itertools
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.join(HERE, "cache", "hinge")
JC = 1.444


def build():
    src = os.path.join(HERE, "c", "hinge.c")
    if not os.path.exists(EXE) or os.path.getmtime(EXE) < os.path.getmtime(src):
        os.makedirs(os.path.dirname(EXE), exist_ok=True)
        subprocess.run(["gcc", "-O3", "-march=native", "-o", EXE, src, "-lm"], check=True)


def point(n, X, Y, Z, J, r, lam, therm, sweeps, seed=1, state=-1):
    a = [EXE] + [str(x) for x in (n, X, Y, Z, J, r, lam, therm, sweeps, seed, state)]
    return tuple(map(float, subprocess.run(a, capture_output=True, text=True, check=True).stdout.split()))


def steps(jobs, name=None, workers=2, ngauss=4):
    """jobs: dicts n X Y Z J r therm sweeps [state seed] -> the same with f, err (and the integrand)"""
    build()
    x, w = np.polynomial.legendre.leggauss(ngauss)
    x, w = (x + 1) / 2, w / 2

    def one(j):
        p = [point(j["n"], j["X"], j["Y"], j["Z"], j["J"], j["r"], l, j["therm"], j["sweeps"], j.get("seed", 1) + 100 * k, j.get("state", -1)) for k, l in enumerate(x)]
        f = j["J"] * sum(a * q[0] for a, q in zip(w, p))
        e = j["J"] * sum((a * q[1]) ** 2 for a, q in zip(w, p)) ** 0.5
        return dict(j, f=round(f, 6), err=round(e, 6), integrand=[round(q[0], 5) for q in p], order=round(p[0][3], 4), order_of_mean=round(p[0][4], 4))
    res = []
    with ThreadPoolExecutor(workers) as ex:
        for q in ex.map(one, jobs):
            res.append(q)
            print(json.dumps(q), flush=True)
            if name:
                json.dump(res, open(os.path.join(HERE, name), "w"), indent=1)
    return res


def J(n, L, coupling, r, sweeps, **k):
    return dict(n=n, X=L, Y=2 * L, Z=L, J=coupling, r=r, therm=sweeps // 20, sweeps=sweeps, **k)


SCALING = [J(2, 8, JC, r, 2000000) for r in range(8)] + [J(2, 16, JC, r, 1000000) for r in range(8)] + [J(2, 24, JC, r, 1000000) for r in (4, 7, 10)]
AWAY = [J(2, L, 1.0, r, 1000000) for L, rs in ((8, range(4)), (16, (0, 1, 2, 3, 4))) for r in rs]
SHEETS = [J(3, 8, c, r, 1000000) for c in (1.0, JC) for r in range(4)]


PAIRS = {30: "states 0 and 2 (1, across the slit, is missing)", 90: "states 1 and 2 (0, along the slit and across the hinge, is missing)",
         150: "states 0 and 1 (2, along the hinge, is missing)"}


def ordered(couplings=(3.0, 5.0), L=12, rs=(0, 1, 2, 3), sweeps=60000, therm=6000, seeds=range(1, 9), workers=2):
    """Ordered phase.  Every measurement is sorted by the 60 degree sector that holds the angle of the staggered order of both
    sheets at that moment (30, 90, 150 mod 180); measurements with the sheets in different sectors are left out.
    -> f(r) in each of the three constrained ensembles; errors from independent runs."""
    build()
    x, w = np.polynomial.legendre.leggauss(4)
    x, w = (x + 1) / 2, w / 2
    jobs = [(J_, r, k, sd) for J_ in couplings for r in rs for k in range(4) for sd in seeds]

    def one(j):
        J_, r, k, sd = j
        q = point(2, L, 2 * L, L, J_, r, x[k], therm, sweeps, 1000 * sd + 100 * k + 10 * r, (1, 5, 6)[sd % 3])
        return j, q[-6:]
    data = {}
    with ThreadPoolExecutor(workers) as ex:
        for (J_, r, k, sd), q in ex.map(one, jobs):
            for c in range(3):
                if q[2 * c + 1] > 0:
                    data.setdefault((J_, r, k, c), []).append((q[2 * c], q[2 * c + 1]))
    out = []
    for J_ in couplings:
        for c, name in enumerate((30, 90, 150)):
            for r in rs:
                f, v = 0.0, 0.0
                for k in range(4):
                    a = np.array(data[J_, r, k, c])
                    m = np.average(a[:, 0], weights=a[:, 1])
                    n = len(a)
                    f += w[k] * m
                    v += w[k] ** 2 * n / (n - 1) * ((a[:, 1] * (a[:, 0] - m)) ** 2).sum() / a[:, 1].sum() ** 2
                out.append(dict(J=J_, L=L, r=r, cls=name, state=PAIRS[name], f=round(float(J_ * f), 5), err=round(float(J_ * v ** 0.5), 5)))
                print(json.dumps(out[-1]), flush=True)
    json.dump(out, open(os.path.join(HERE, "results_hinge_ordered.json"), "w"), indent=1)
    return out


def exact_small(J, r, lam):
    """2 sheets of 2 x 2 x 2: <E_crossed - E_straight> per length, by the transfer matrix along z over the 8 blocks of a layer."""
    sites = [(k, x, y) for k in range(2) for x in range(2) for y in range(2)]
    st = np.array(list(itertools.product(range(3), repeat=8)), dtype=np.int8)
    c = lambda a, p, q: ((st[:, sites.index(p)] == st[:, sites.index(q)]) & (st[:, sites.index(p)] != a)).astype(float)
    E, D = np.zeros(len(st)), np.zeros(len(st))
    for k, x, y in sites:
        E += c(0, (k, x, y), (k, 1 - x, y))
        if y == 0:
            E += c(1, (k, x, 0), (k, x, 1))
        else:
            a, b = c(1, (k, x, 1), (k, x, 0)), c(1, (k, x, 1), (1 - k, x, 0))
            E += b if x < r else (1 - lam) * a + lam * b if x == r else a
            if x == r:
                D += b - a
    V = np.ones((1, 1))
    v = np.array([[np.exp(-J * (s == t and s != 2)) for t in range(3)] for s in range(3)])
    for _ in range(8):
        V = np.kron(V, v)
    w = np.exp(-J * E)
    V2 = V * V.T
    Z = w @ V2 @ w
    return float((w * D) @ V2 @ w / Z)


def tests():
    build()
    for r, lam in ((0, 0.5), (1, 0.3)):
        ex = exact_small(1.2, r, lam)
        q = point(2, 2, 2, 2, 1.2, r, lam, 1000, 4000000)
        assert abs(q[0] - ex) < 5 * q[1], (ex, q)
        print("  slit", r, "weight", lam, "exact", round(ex, 5), "sampled", round(q[0], 5), "+-", round(q[1], 5))
    print("m1_hinge tests passed")


if __name__ == "__main__":
    if "--tests" in sys.argv:
        tests()
    elif "ordered" in sys.argv:
        ordered()
    elif "run" in sys.argv:
        steps(SHEETS + AWAY, "results_hinge_sheets.json")
        steps(SCALING, "results_hinge_scaling.json")
