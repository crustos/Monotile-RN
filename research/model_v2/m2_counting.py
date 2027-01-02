"""
m2_counting.py -- model_v2, stage T1: the stiffness of the lapse from counting alone, on the plane.

Without directors the matchings between two towers depend on their heights only and can be summed exactly:
  C(n, m) = 1 + sum over k of f^k (n m / 2 k) [u^(n-k) v^(m-k)] G^k,   G = (1 + u v) / ((1 - u^2)(1 - v^2)).
Found here: kappa at wave number q is 3/8 + c / (n0 q^2), c = (d - 1) / 2 in d dimensions of space (README, T1).
  python3 research/model_v2/m2_counting.py --tests | --run      results_counting.json
"""
import ctypes
import json
import os
import subprocess
import sys
from math import comb

import m2_towers as T
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def ways(n, m, f=1):
    """Order-keeping matchings of two rings of n and m layers with alternating colours, weighted f for each match."""
    tot = 1
    for k in range(1, min(n, m) + 1):
        A, B = n - k, m - k
        g = sum(comb(k, t) * comb((A - t) // 2 + k - 1, k - 1) * comb((B - t) // 2 + k - 1, k - 1) for t in range(min(k, A, B) + 1) if not (A - t) % 2 and not (B - t) % 2)
        tot += n * m * g * f ** k // (2 * k) if f == int(f) else n * m * g * f ** k / (2 * k)
    return tot


def table(H):
    """ln ways(2 a, 2 b) at f = 1, from logarithms of factorials (all terms are positive)."""
    from math import lgamma
    lf = np.array([lgamma(i + 1) for i in range(8 * H + 8)])
    lc = lambda a, b: lf[a] - lf[b] - lf[a - b]
    W = np.zeros((H, H))
    for a in range(1, H):
        for b in range(1, a + 1):
            n, m = 2 * a, 2 * b
            k, t = np.meshgrid(np.arange(1, m + 1), np.arange(0, m + 1), indexing="ij")
            ok = (t <= k) & (t <= m - k) & ((n - k - t) % 2 == 0)                   # n and m are even, so both gaps have the parity of k + t
            k, t = k[ok], t[ok]
            x = np.log(n * m / (2. * k)) + lc(k, t) + lc((n - k - t) // 2 + k - 1, k - 1) + lc((m - k - t) // 2 + k - 1, k - 1)
            W[a, b] = W[b, a] = np.logaddexp(0, x.max() + np.log(np.exp(x - x.max()).sum()))
    return W


def closed(n, m):
    """Ways to join or close the facing sides of two rings when no side is free (PLAN.md, Section 7): k sides across, the rest in pairs of next layers."""
    ring = lambda n, k: n * comb((n - k) // 2 + k - 1, k - 1) // k
    return 2 + sum(ring(n, k) * ring(m, k) * k // 2 for k in range(2, min(n, m) + 1, 2))


def table_closed(H):
    from math import log
    W = np.zeros((H, H))
    for a in range(1, H):
        for b in range(1, a + 1):
            W[a, b] = W[b, a] = log(closed(2 * a, 2 * b))
    return W


def heights(d, L, n0, therm, nmeas, every, seed=1, W=None, H=None):
    so = os.path.join(HERE, "cache", "heights.so")
    src = os.path.join(HERE, "c", "heights.c")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src):
        os.makedirs(os.path.dirname(so), exist_ok=True)
        subprocess.run(["gcc", "-O3", "-march=native", "-shared", "-fPIC", "-o", so, src, "-lm"], check=True)
    H = H or (max(n0 // 2 * 4, 32) if d > 1 else n0 * 3)
    W = table(H) if W is None else W
    h = np.full(L ** d, n0 // 2, np.int32)
    out = np.zeros((nmeas, L ** d), np.int32)
    p = lambda a, t: a.ctypes.data_as(ctypes.POINTER(t))
    W = np.ascontiguousarray(W)
    ctypes.CDLL(so).heights(d, L, H, p(W, ctypes.c_double), p(h, ctypes.c_int), ctypes.c_long(therm), nmeas, every, ctypes.c_uint64(seed), p(out, ctypes.c_int))
    assert out.max() < 2 * (H - 1), "a tower reached the end of the table"
    return out.reshape((nmeas,) + (L,) * d)


def stiff(n, shells=6):
    """1 / kappa by shells of equal lattice q^2, for any number of dimensions."""
    d, L = n.ndim - 1, n.shape[1]
    a = abs(np.fft.fftn(n.astype(float), axes=range(1, d + 1))) ** 2 / L ** d
    w = 2 - 2 * np.cos(2 * np.pi * np.arange(L) / L)
    h = np.round(sum(np.meshgrid(*[w] * d, indexing="ij")), 8)
    qs = np.unique(h)[1:shells + 1]
    return qs, np.stack([a[:, h == q].mean(1) * q for q in qs], 1) / n.mean()


def fit(D, want=3 / 8):
    """kappa(q) = k0 + b / n0 + e q^2 + c / (n0 q^2), for each dimension."""
    for d in sorted({r["d"] for r in D}):
        X, y, w = [], [], []
        for r in D:
            if r["d"] == d:
                for q, k, e in zip(r["q2"], r["kappa"], r["err"]):
                    X.append([1, 1 / r["n0"], q, 1 / (r["n0"] * q)]); y.append(k); w.append(1 / e)
        X, y, w = np.array(X), np.array(y), np.array(w)
        C = np.linalg.inv((X * w[:, None] ** 2).T @ X)
        p = C @ (X.T @ (w ** 2 * y))
        x2 = ((y - X @ p) ** 2 * w ** 2).sum() / (len(y) - 4)
        print(f"     d = {d}: k0 = {p[0]:.4f}({C[0, 0] ** .5 * max(1, x2 ** .5):.4f})   c = {p[3]:.3f}({C[3, 3] ** .5 * max(1, x2 ** .5):.3f}), expected {want:.4f} and {(d - 1) / 2}   chi2 per degree {x2:.2f}")


def test_ways():
    for n in (2, 4, 6):
        for m in (2, 4, 6, 8):
            b = len(T.matchings(n, m, 0, 1))
            assert ways(n, m) == b, (n, m, ways(n, m), b)
    W = table(20)
    from math import log
    assert max(abs(W[a, b] - log(ways(2 * a, 2 * b))) for a in range(1, 20) for b in range(1, 20)) < 1e-9
    import m2_closed as K
    for n in (2, 4, 6):
        for m in (2, 4, 6):
            assert closed(n, m) == len(K.links(n, m, 0, 1)), (n, m)
    print("     ring matchings equal a list of all of them up to 6 and 8 layers")


if __name__ == "__main__":
    if "--tests" in sys.argv:
        test_ways()
        print("ok   test_ways")
    elif "--closed" in sys.argv:
        D = []
        for d, L, n0, nm, ev in ((1, 16, 64, 20000, 80), (2, 8, 16, 40000, 20), (2, 8, 32, 40000, 20), (2, 16, 32, 15000, 40), (2, 16, 64, 15000, 40), (3, 6, 16, 15000, 20), (3, 8, 32, 8000, 20)):
            H = max(n0 // 2 * 4, 40) if d > 1 else n0 * 3
            n = heights(d, L, n0, 300 * ev, nm, ev, W=table_closed(H), H=H)
            qs, A = stiff(n)
            v, e = T.jack(lambda m: A[m].mean(0), len(A))
            D.append({"d": d, "L": L, "n0": n0, "q2": qs.tolist(), "kappa": (1 / v).tolist(), "err": (e / v ** 2).tolist(), "spread": float(n.std() / n0), "tau": T.tau(A[:, 0])})
            print(d, L, n0, "kappa by shell", " ".join("%.3f(%.3f)" % x for x in zip(1 / v, e / v ** 2)), "tau %.1f" % D[-1]["tau"], flush=True)
        json.dump(D, open(os.path.join(HERE, "results_counting_closed.json"), "w"))
        fit([r for r in D if r["d"] > 1], 5 ** .5 / 8)
    else:
        D = []
        for d, L, n0, nm, ev in ((1, 16, 32, 40000, 40), (1, 16, 64, 40000, 80), (1, 32, 64, 20000, 200), (2, 8, 16, 40000, 20), (2, 8, 32, 40000, 20), (2, 16, 32, 20000, 40),
                                 (2, 16, 64, 20000, 40), (2, 24, 48, 12000, 60), (3, 6, 16, 20000, 20), (3, 8, 16, 10000, 20), (3, 8, 32, 10000, 20)):
            n = heights(d, L, n0, 300 * ev, nm, ev)
            qs, A = stiff(n)
            v, e = T.jack(lambda m: A[m].mean(0), len(A))
            D.append({"d": d, "L": L, "n0": n0, "q2": qs.tolist(), "kappa": (1 / v).tolist(), "err": (e / v ** 2).tolist(), "spread": float(n.std() / n0), "tau": T.tau(A[:, 0])})
            print(d, L, n0, "kappa by shell", " ".join("%.3f(%.3f)" % x for x in zip(1 / v, e / v ** 2)), "spread %.3f" % D[-1]["spread"], "tau %.1f" % D[-1]["tau"], flush=True)
        json.dump(D, open(os.path.join(HERE, "results_counting.json"), "w"))
        fit(D)
