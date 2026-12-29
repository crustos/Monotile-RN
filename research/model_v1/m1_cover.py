"""
m1_cover.py -- model_v1, stage S5b: directors on two-sheet covers whose hinges move.

Links carry U = 0, 1 (does the link change sheet?); a square with an odd sum is a unit of hinge of deficit -360 degrees, along
the axis normal to it.  Weight exp(-J D - sum over a of mu_a (hinge units along a)).

  python3 research/model_v1/m1_cover.py directions   hinge densities by direction, and the shares of the ordered states
  python3 research/model_v1/m1_cover.py critical     the director transition while hinges move
  python3 research/model_v1/m1_cover.py --tests
"""
import itertools
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.join(HERE, "cache", "cover")


def build():
    src = os.path.join(HERE, "c", "cover.c")
    if not os.path.exists(EXE) or os.path.getmtime(EXE) < os.path.getmtime(src):
        os.makedirs(os.path.dirname(EXE), exist_ok=True)
        subprocess.run(["gcc", "-O3", "-march=native", "-o", EXE, src, "-lm"], check=True)


def simulate(L, J, mu, therm, meas, every, seed=1, start=-1):
    """-> (array: D, re, im, hinge density along 0, 1, 2), identity (1 when the sampler and its weights agree)"""
    build()
    mu = (mu,) * 3 if np.isscalar(mu) else mu
    r = subprocess.run([EXE] + [str(x) for x in (L, J, *mu, therm, meas, every, seed, start)], capture_output=True, text=True, check=True).stdout
    body, last = r.rsplit("#", 1)
    return np.array(body.split(), float).reshape(-1, 6), float(last)


def gauge_exact(mu):
    """J = 0, L = 2: hinge density along each axis from all 2^24 link settings (24 squares)."""
    idx = lambda x, y, z: 4 * (x % 2) + 2 * (y % 2) + z % 2
    conf = np.arange(2 ** 24, dtype=np.uint32)
    bit = lambda a, i: (conf >> np.uint32(8 * a + i)) & 1
    n = [np.zeros(2 ** 24, dtype=np.int16) for _ in range(3)]
    for x in itertools.product(range(2), repeat=3):
        for a in range(3):
            b, d = (a + 1) % 3, (a + 2) % 3
            e = lambda k: tuple(int(m == k) for m in range(3))
            p = lambda *w: idx(*[sum(q) for q in zip(x, *w)])
            n[a] += (bit(b, p()) ^ bit(d, p(e(b))) ^ bit(b, p(e(d))) ^ bit(d, p())).astype(np.int16)
    w = np.exp(-sum(m * k for m, k in zip(mu, n)))
    return [float((w * k).sum() / w.sum() / 8) for k in n]


def binned(x, nb=20):
    n = len(x) // nb * nb
    b = np.asarray(x[:n]).reshape(nb, -1, *np.shape(x)[1:]).mean(1)
    return b.mean(0), b.std(0, ddof=1) / nb ** 0.5


def classes(x, least=0.5):
    """Class of every measurement: 0, 1, 2 = the missing director; -1 when the common order of the two sheets is below least."""
    ang = np.degrees(np.arctan2(x[:, 2], x[:, 1])) % 180
    c = np.array([1, 0, 2])[np.minimum((ang // 60).astype(int), 2)]           # sectors centred on 30, 90, 150
    return np.where(np.hypot(x[:, 1], x[:, 2]) > least, c, -1)


def directions(jobs, L=8, runs=16, meas=20000, every=10, workers=2):
    """jobs: (J, mu).  Independent runs, starts spread over the classes.  -> hinge density along the missing director and along
    the other two; share of the three classes; errors from the runs."""
    build()
    tasks = [(J, mu, k) for J, mu in jobs for k in range(runs)]

    def one(q):
        J, mu, k = q
        x, _ = simulate(L, J, mu, 4000, meas, every, seed=50 + k, start=(1, 5, 6, 3, 7, 2)[k % 6])
        c = classes(x)
        n = np.array([(c == a).sum() for a in range(3)])
        h = np.array([x[c == a, 3:].sum(0) for a in range(3)])
        flips = int((np.diff(c[c >= 0]) != 0).sum())
        return n, h, len(c), flips
    with ThreadPoolExecutor(workers) as ex:
        out = list(ex.map(one, tasks))
    res = []
    for q, (J, mu) in enumerate(jobs):
        r = out[q * runs:(q + 1) * runs]
        n, h = np.array([a[0] for a in r]), np.array([a[1] for a in r])

        def est(keep):
            N, H = n[keep].sum(0), h[keep].sum(0)
            d = H / N[:, None]                                           # d[class][axis]
            return np.concatenate([d.ravel(), N / N.sum()])
        full = est(np.arange(runs))
        jk = np.array([est(np.arange(runs) != b) for b in range(runs)])
        err = np.sqrt((runs - 1) * ((jk - jk.mean(0)) ** 2).mean(0))
        row = dict(L=L, J=J, mu=mu, ordered_share=round(float(n.sum() / sum(a[2] for a in r)), 3), changes_of_class=sum(a[3] for a in r),
                   density_by_missing_director={str(a): [[round(float(full[3 * a + b]), 5), round(float(err[3 * a + b]), 5)] for b in range(3)] for a in range(3)},
                   class_share=[[round(float(full[9 + a]), 3), round(float(err[9 + a]), 3)] for a in range(3)])
        res.append(row)
        print(json.dumps(row), flush=True)
    return res


CRITICAL = [(L, J, mu, me, ev) for mu, Js in ((0.6, (1.31, 1.33, 1.35)), (1.4, (1.37, 1.385, 1.40))) for J in Js
            for L, me, ev in ((8, 40000, 10), (12, 30000, 10), (16, 20000, 20), (24, 10000, 25))]


def critical(jobs, name=None, workers=2):
    """Director transition with moving hinges.  U = <m^4>/<m^2>^2, chi/L^2 (constant in L at a transition with eta = 0), and
    the histogram of the order m in ten bins (two peaks with a gap that deepens would mean a jump)."""
    build()

    def one(j):
        L, J, mu, me, ev = j
        x, _ = simulate(L, J, mu, me * ev // 10, me, ev, seed=9)
        m2 = x[:, 1] ** 2 + x[:, 2] ** 2
        b = m2[:me // 20 * 20].reshape(20, -1)
        g = lambda y: np.array([(y ** 2).mean() / y.mean() ** 2, y.mean() * L])
        jk = np.array([g(np.delete(b, k, 0).ravel()) for k in range(20)])
        e = np.sqrt(19 * ((jk - jk.mean(0)) ** 2).mean(0))
        f = g(m2)
        h, _ = np.histogram(np.sqrt(m2), bins=10, range=(0, 0.45))
        return dict(L=L, J=J, mu=mu, U=[round(float(f[0]), 4), round(float(e[0]), 4)], chi_over_L2=[round(float(f[1]), 4), round(float(e[1]), 4)],
                    hinges=round(float(x[:, 3:].mean()), 5), D=round(float(x[:, 0].mean()), 5), D_var=round(float(2 * L ** 3 * x[:, 0].var()), 4),
                    histogram=(h / len(m2)).round(3).tolist())
    res = []
    with ThreadPoolExecutor(workers) as ex:
        for r in ex.map(one, jobs):
            res.append(r)
            print(json.dumps(r), flush=True)
            if name:
                json.dump(res, open(os.path.join(HERE, name), "w"), indent=1)
    return res


def tests():
    mu = (0.9, 0.6, 0.6)
    ex = gauge_exact(mu)
    x, one = simulate(2, 0.0, mu, 1000, 200000, 2)
    m, e = binned(x[:, 3:])
    assert all(abs(a - b) < 5 * c for a, b, c in zip(m, ex, e)), (m, ex, e)
    # directors: with hinges forbidden the two sheets are two copies of the model of S3d
    import m1_director as D
    x, one = simulate(8, 1.444, 30.0, 2000, 20000, 5)
    a, ea = binned(x[:, 0])
    y = D.simulate(0, 8, 1.444, 2000, 40000, 5)
    b, eb = binned(y[:, 0])
    assert x[:, 3:].max() == 0 and abs(a - b) < 5 * np.hypot(ea, eb), (a, b, ea, eb)
    x, one = simulate(6, 1.2, 0.8, 2000, 40000, 2)
    assert abs(one - 1) < 0.01, one
    print("m1_cover tests passed: exact gauge theory on L = 2; two copies of the director model without hinges; identity", one)


if __name__ == "__main__":
    if "--tests" in sys.argv:
        tests()
    elif "directions" in sys.argv:
        res = directions([(3.0, (m,) * 3) for m in (1.0, 1.4, 1.55)] + [(5.0, (1.4,) * 3), (3.0, (1.6, 1.6, 1.2)), (3.0, (1.2, 1.2, 1.6))])
        res += directions([(3.0, (1.6, 1.6, 1.2)), (3.0, (1.2, 1.2, 1.6))], L=12, meas=20000)
        json.dump(res, open(os.path.join(HERE, "results_cover_directions.json"), "w"), indent=1)
    elif "critical" in sys.argv:
        critical(CRITICAL, "results_cover_critical.json")
