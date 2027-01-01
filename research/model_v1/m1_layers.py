"""
m1_layers.py -- model_v1, stage S10: a lapse that fluctuates.

Columns of rods of directors (strip W = 2 of m1_first.py), each a ring in time with its own number of layers n_x.  Neighbouring
columns are joined by a matching that keeps the order in time; unmatched rods have a free side; layers come in pairs.
The sum over all of it, at fixed total volume (c/layers.c).  Stiffness of the lapse: kappa = n0 / (<|n_q|^2> (2 - 2 cos q)).

  python3 research/model_v1/m1_layers.py --run NAME    results in results_layers.json, resumes
  python3 research/model_v1/m1_layers.py --tests       needs gcc
"""
import ctypes
import itertools
import json
import os
import subprocess
import sys
import time

import m1_first as F
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SO = os.path.join(HERE, "cache", "layers.so")


def lib():
    src = os.path.join(HERE, "c", "layers.c")
    if not os.path.exists(SO) or os.path.getmtime(SO) < os.path.getmtime(src):
        os.makedirs(os.path.dirname(SO), exist_ok=True)
        tmp = SO + str(os.getpid())
        subprocess.run(["gcc", "-O3", "-march=native", "-shared", "-fPIC", "-o", tmp, src, "-lm"], check=True)
        os.replace(tmp, SO)
    return ctypes.CDLL(SO)


def tables(J, f=1., W=2, free=False):
    """Weights in time M, between columns B = f R^2, violated bonds of each, order operator."""
    st = F.Strip(J, W)
    M, B = st.M.copy(), f * st.R ** 2
    ref = F.Strip(1., W)
    uM, uB = -np.log(ref.M), -2 * np.log(ref.R)                          # J = 1: the logarithm counts violations
    if free:                                                             # no matter: every state has the same weight
        M, B, uM, uB = np.ones_like(M) / len(M), f * np.ones_like(B), 0 * uM, 0 * uB
    return M, B, uM, uB, st.O["y"]


def simulate(N, n0, T, therm, nmeas, every=2, alpha=.01, seed=1, lz=None, opened=False, swap=None):
    """T: tables for all columns; swap: {column: tables} for columns with other weights (M of the column, B to both sides)."""
    d = len(T[0])
    M, B = np.repeat(T[0][None], N, 0), np.repeat(T[1][None], N, 0)
    for x, t in (swap or {}).items():
        M[x] = t[0]
        B[x] = B[x] ** .5 * t[1] ** .5
        B[(x - 1) % N] = B[(x - 1) % N] ** .5 * t[1] ** .5
    row = 3 * N + 4
    out = np.zeros((nmeas, row))
    p = lambda a: np.ascontiguousarray(a, float).ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    keep = [np.ascontiguousarray(a, float) for a in (M, B, np.zeros(N) if lz is None else lz, T[2], T[3], T[4])]
    nm = ctypes.c_int()
    lib().run(N, n0, d, *[p(a) for a in keep], ctypes.c_double(alpha), therm, nmeas, every, int(opened), ctypes.c_uint64(seed), p(out), ctypes.byref(nm))
    return {"V": out[:, 0], "n": out[:, 1:1 + N], "k": out[:, 1 + N:1 + 2 * N], "u": out[:, 1 + 2 * N:1 + 3 * N], "m": out[:, 1 + 3 * N], "m1": out[:, 2 + 3 * N:]}


def blocks(x, nb=10):
    x = np.asarray(x)
    b = np.array([y.mean(0) for y in np.array_split(x, nb)])
    return b.mean(0), b.std(0, ddof=1) / nb ** .5


def uniform(N, n0, J, f, therm, nmeas, seed=1, free=False, every=2):
    r = simulate(N, n0, tables(J, f, free=free), therm, nmeas, every, seed=seed)
    n = r["n"]
    q = 2 * np.pi * np.arange(1, N // 2 + 1) / N
    a = abs(np.fft.fft(n, axis=1)[:, 1:N // 2 + 1]) ** 2 / N * (2 - 2 * np.cos(q)) / n.mean()
    A, dA = blocks(a)
    m = r["m"] / r["V"]
    half = [1 / a[:len(a) // 2].mean(0)[0], 1 / a[len(a) // 2:].mean(0)[0]]
    return {"n": n.mean(), "inv": A.tolist(), "dinv": dA.tolist(), "halves": half, "matched": blocks(r["k"].sum(1) / r["V"]), "viol": blocks(r["u"].sum(1) / r["V"]),
            "m2": blocks(m ** 2), "m4": blocks(m ** 4), "U": (m ** 4).mean() / (m ** 2).mean() ** 2, "chi": (r["m"] ** 2 / r["V"]).mean(),
            "xi": None, "m1": (r["m1"] ** 2).sum(1).mean() / (r["m"] ** 2).mean()}


def block(N, n0, J, J2, width, f, therm, nmeas, seed=1):
    """Columns 0..width-1 have the coupling J2; the others J."""
    t2 = tables(J2, f)
    r = simulate(N, n0, tables(J, f), therm, nmeas, 2, seed=seed, swap={x: t2 for x in range(width)})
    n, dn = blocks(r["n"])
    u, _ = blocks(r["u"])
    return {"n": n.tolist(), "dn": dn.tolist(), "u": u.tolist()}


def kappa(rows, waves=4):
    """Weighted mean of the stiffness over the longest waves of several runs, and its error."""
    K = np.array([x for r in rows for x in r["inv"][:waves]])
    W = np.array([x ** -2 for r in rows for x in r["dinv"][:waves]])
    m = (K * W).sum() / W.sum()
    return 1 / m, W.sum() ** -.5 * max(1, np.sqrt((W * (K - m) ** 2).sum() / (len(K) - 1))) / m ** 2


def profile(N, width, de, k, linear=True):
    """Change of n_x / n0 for an extra energy de for each layer in the columns 0..width-1, at fixed volume, from the action
    (k / 2) sum (n' - n)^2 / (mean n of the two): first order in de, or the full minimum."""
    e = np.where(np.arange(N) < width, de, 0.)
    E = np.fft.fft(e - e.mean())
    h = 2 - 2 * np.cos(2 * np.pi * np.fft.fftfreq(N))
    h[0] = 1
    y = -np.fft.ifft(E / (k * h)).real
    if linear:
        return y
    from scipy.optimize import minimize

    def S(y):
        n = np.exp(y)
        n = n / n.mean()
        m = np.roll(n, -1)
        return (k * (m - n) ** 2 / (m + n)).sum() + (e * n).sum()
    n = np.exp(minimize(S, np.log(np.clip(1 + y, .1, None)), method="BFGS", options={"gtol": 1e-9}).x)
    return n / n.mean() - 1


SIZES = ((16, 16, 20000, 100000), (32, 32, 20000, 60000), (64, 64, 20000, 30000))
RUNS = {"free": ("uniform", [(N, n, 1., 1., t, m, 1, True) for N, n, t, m in SIZES]),
        "uniform": ("uniform", [(N, n, J, 1., t, m, s) for N, n, t, m in SIZES for J in (1., 2., 3., 4., 6., 10.) for s in (1, 2)]),
        "long": ("uniform", [(N, 4 * N, j, 1., 10000, m, 1) for N, m in ((16, 30000), (32, 15000)) for j in (1., 3., 10.)]
                 + [(16, 64, 1., 1., 10000, 30000, 1, True), (32, 128, 1., 1., 10000, 15000, 1, True)]),
        "ties": ("uniform", [(N, 2 * N, j, f, 10000, m, 1) for N, m in ((16, 30000), (32, 15000)) for j in (3., 10.) for f in (2., 4., 8., 16., 32.)]),
        "turn": ("uniform", [(N, 2 * N, j, f, 20000, m, s) for s in (1, 2) for N, m in ((16, 80000), (32, 60000)) for j, fs in ((10., (10., 12., 14.)), (3., (24., 32., 40.))) for f in fs]),
        "block": ("block", [(32, 128, 1., 1. + d, 8, 1., 10000, 20000, s) for s in (1, 2, 3, 4) for d in (.015, -.015)]
                  + [(32, 128, 3., 3. + d, 8, 1., 10000, 20000, s) for s in (1, 2, 3, 4) for d in (.1, -.1)]),
        "blockf": ("block", [(32, 64, 3., 3. + d, 8, 8., 20000, 30000, s) for s in (1, 2, 3, 4) for d in (.4, -.4)])}


def work(job):
    t = time.time()
    f, a = job
    return dict(globals()[f](*a), job=[f, list(a)], sec=round(time.time() - t))


def many(name, jobs=None, cores=2):
    import multiprocessing as mp
    lib()
    path = os.path.join(HERE, "results_layers.json")
    f, todo = RUNS[name] if jobs is None else jobs
    D = json.load(open(path)) if os.path.exists(path) else {}
    done = [x["job"][1] for x in D.get(name, [])]
    todo = [(f, a) for a in todo if json.loads(json.dumps(a)) not in done]
    with mp.get_context("fork").Pool(cores) as pool:
        for r in pool.imap_unordered(work, todo):
            D = json.load(open(path)) if os.path.exists(path) else {}
            D.setdefault(name, []).append(json.loads(json.dumps(r, default=float)))
            json.dump(D, open(path, "w"))
            yield r


# --- tests -------------------------------------------------------------------------------------------------------------------
def test_small():
    """Two columns with 2 or 4 (and up to 6) layers, one row of directors (3 states): all spaces by brute force."""
    J, f = 1.2, .8
    st = F.Strip(J, 1)
    M, B = st.M, f * st.R ** 2
    alpha, V0 = .08, 6

    def matchings(n, m):
        """Order-keeping matchings of two rings with colours k % 2 and (k + 1) % 2, as lists of pairs."""
        out = [()]
        for k in range(1, min(n, m) + 1):
            for a in itertools.combinations(range(n), k):
                for b in itertools.combinations(range(m), k):
                    for r in range(k):
                        p = tuple((a[i], b[(i + r) % k]) for i in range(k))
                        if all(i % 2 != (j + 1) % 2 for i, j in p):
                            out.append(p)
        return out
    w = {}
    for n in (2, 4, 6):
        for m in (2, 4, 6):
            if n + m > 8:
                continue
            tot = np.zeros(3)
            for p in matchings(n, m):
                # transfer over the spins by plain summation
                z = 0.
                A = np.ones(())
                idx = [chr(97 + i) for i in range(n + m)]
                terms, ops = [], []
                for i in range(n):
                    terms.append(idx[i] + idx[(i + 1) % n]); ops.append(M)
                for i in range(m):
                    terms.append(idx[n + i] + idx[n + (i + 1) % m]); ops.append(M)
                for i, j in p:
                    terms.append(idx[i] + idx[n + j]); ops.append(B)
                z = float(np.einsum(",".join(terms) + "->", *ops, optimize="greedy"))
                tot += np.array([z, z * len(p), 0]) / (n * m)
            w[n, m] = tot * np.exp(-alpha * (n + m - V0) ** 2)
    # the program centres the volume term at N n0 = 4; a weight exp(2 alpha (V0 - 4)) for each layer, put into M, moves it to V0
    T = (M * np.exp(2 * alpha * (V0 - 4)), B, 0 * M, 0 * M, np.zeros(3))
    r = simulate(2, 2, T, 0, 400000, 2, alpha=alpha, opened=True, seed=5)
    n, k = r["n"], r["k"]
    ok = n.sum(1) <= 8
    Z = sum(v[0] for v in w.values())
    for (a, b), v in w.items():
        s = (n[ok][:, 0] == a) & (n[ok][:, 1] == b)
        q, e = blocks(s, 40)
        assert abs(q - v[0] / Z) < 5 * e + 1e-3, ((a, b), q, e, v[0] / Z)
        q, e = blocks(k[ok][:, 0] * s, 40)
        assert abs(q - v[1] / Z) < 5 * e + 2e-3, ("k", (a, b), q, e, v[1] / Z)


def test_counting():
    """Without matter the number of matchings of n with m layers falls off as exp(-(3/16) (n - m)^2 / n): kappa = 3/8."""
    from math import comb, log

    def count(n, m):
        tot = 0
        for k in range(min(n, m) + 1):
            K, A, B = k + 1, n - k, m - k
            tot += sum(comb(K, t) * comb((A - t) // 2 + k, k) * comb((B - t) // 2 + k, k) for t in range(min(K, A, B) + 1) if not (A - t) % 2 and not (B - t) % 2)
        return tot
    a = [(log(count(n, n)) - log(count(n - 8, n + 8))) * 2 * n / 256 for n in (100, 200)]
    assert abs(2 * a[1] - a[0] - .375) < 1e-3, a


if __name__ == "__main__":
    if "--tests" in sys.argv:
        for name, f in list(globals().items()):
            if name.startswith("test_"):
                f()
                print("ok  ", name)
    elif "--run" in sys.argv:
        for r in many(sys.argv[sys.argv.index("--run") + 1]):
            print(r["job"], r["sec"], "s", flush=True)
