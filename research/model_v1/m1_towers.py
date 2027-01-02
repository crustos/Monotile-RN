"""
m1_towers.py -- model_v1, stage S11: a lapse that fluctuates over the plane.

Towers of single cubes of directors on an X x Y torus, each a ring in time with its own even number of cubes; the four sides of a
tower are joined to its neighbours by matchings that keep the order in time (c/towers.c).  Directors: 0 along x, 1 along y, 2 time.

  python3 research/model_v1/m1_towers.py --run NAME    results in results_towers.json, resumes
  python3 research/model_v1/m1_towers.py --tests       needs gcc
"""
import ctypes
import itertools
import json
import os
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SO = os.path.join(HERE, "cache", "towers.so")


def lib():
    src = os.path.join(HERE, "c", "towers.c")
    if not os.path.exists(SO) or os.path.getmtime(SO) < os.path.getmtime(src):
        os.makedirs(os.path.dirname(SO), exist_ok=True)
        tmp = SO + str(os.getpid())
        subprocess.run(["gcc", "-O3", "-march=native", "-shared", "-fPIC", "-o", tmp, src, "-lm"], check=True)
        os.replace(tmp, SO)
    return ctypes.CDLL(SO)


def bond(J, a):
    B = np.ones((3, 3))
    for s in range(3):
        if s != a:
            B[s, s] = np.exp(-J)
    return B


def simulate(X, Y, n0, J, f=1., therm=1000, nmeas=1000, every=2, alpha=.01, seed=1, opened=0, scale=1.):
    """J: a number or one for each tower (a joint has the mean of its two towers).  scale: factor in the table in time."""
    J = np.broadcast_to(np.asarray(J, float), X * Y).copy()
    M = np.array([bond(j, 2) * scale for j in J])
    g = np.arange(X * Y).reshape(Y, X)
    B = np.array([[f * bond((J[t] + J[u]) / 2, 0), f * bond((J[t] + J[v]) / 2, 1)] for t, u, v in zip(g.ravel(), np.roll(g, -1, 1).ravel(), np.roll(g, -1, 0).ravel())])
    out, us = np.zeros((nmeas, 9 + X * Y)), np.zeros(X * Y)
    p = lambda a: a.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    M, B = np.ascontiguousarray(M), np.ascontiguousarray(B)
    lib().run(X, Y, n0, p(M), p(B), ctypes.c_double(alpha), therm, nmeas, every, opened, ctypes.c_uint64(seed), p(out), p(us))
    return {"V": out[:, 0], "u": out[:, 1], "k": out[:, 2:4], "M": out[:, 4:7], "closed": out[:, 7].sum() / max(1, out[:, 8].sum()), "n": out[:, 9:].reshape(-1, Y, X), "usite": us.reshape(Y, X) / nmeas}


def blocks(x, nb=10):
    b = np.array([y.mean(0) for y in np.array_split(np.asarray(x), nb)])
    return b.mean(0), b.std(0, ddof=1) / nb ** .5


def ratio(m2, nb=10):
    """Fourth-moment ratio with a jackknife error."""
    a = np.array_split(m2, nb)
    s2, s4, k = (np.array([f(x) for x in a]) for f in (np.sum, lambda x: (x ** 2).sum(), len))
    j = (s4.sum() - s4) / (k.sum() - k) / ((s2.sum() - s2) / (k.sum() - k)) ** 2
    return (m2 ** 2).mean() / m2.mean() ** 2, ((nb - 1) * j.var()) ** .5


WAVES = ((1, 0), (0, 1), (1, 1), (2, 0), (0, 2))


def uniform(L, n0, J, f, therm, nmeas, seed=1, every=2, closed=0):
    r = simulate(L, L, n0, J, f, therm, nmeas, every, seed=seed, opened=4 * closed)
    n = r["n"]
    F2 = abs(np.fft.fft2(n)) ** 2 / L ** 2
    h = 2 - 2 * np.cos(2 * np.pi * np.arange(L) / L)
    inv = np.array([F2[:, b, a] * (h[a] + h[b]) / n.mean() for a, b in WAVES]).T
    I, dI = blocks(inv)
    m = r["M"] / r["V"][:, None]
    m2 = (m ** 2).sum(1)
    Ur, dU = ratio(m2)
    u = r["u"] / r["V"]
    return {"inv": I.tolist(), "dinv": dI.tolist(), "matched": [blocks(r["k"][:, i] / r["V"]) for i in (0, 1)], "viol": blocks(u), "closed": r["closed"],
            "m2": blocks(m2), "ma2": (m ** 2).mean(0).tolist(), "U": Ur, "dU": dU, "halves": [ratio(x)[0] for x in np.array_split(m2, 2)],
            "cv": float(u.var() * r["V"].mean()), "hist_m2": np.histogram(m2, 24, (0, m2.max()))[0].tolist(), "m2max": m2.max(), "hist_u": np.histogram(u, 24, (u.min(), u.max()))[0].tolist(), "urange": [u.min(), u.max()]}


def waves(r):
    """h = sum (2 - 2 cos q) of the waves of a uniform run."""
    L = r["job"][1][0]
    return np.array([4 - 2 * np.cos(2 * np.pi * i / L) - 2 * np.cos(2 * np.pi * j / L) for i, j in WAVES])


def kappa(rows):
    """Stiffness from uniform runs, kappa(q) = kappa + 1 / (2 n0 h), weighted mean and error."""
    K = np.concatenate([1 / np.array(r["inv"]) - 1 / (2 * r["job"][1][1] * waves(r)) for r in rows])
    w = np.concatenate([np.array(r["dinv"]) / np.array(r["inv"]) ** 2 for r in rows]) / K
    w = w ** -2
    m = (w * K).sum() / w.sum()
    return m, w.sum() ** -.5 * m * max(1, np.sqrt((w * (K / m - 1) ** 2).sum() / (len(K) - 1)))


def predict(L, n0, de, w, k):
    """Change of n / n0 when w x w towers have the extra energy de for each layer, first order, fixed volume."""
    e = np.zeros((L, L))
    e[:w, :w] = de
    c = 2 - 2 * np.cos(2 * np.pi * np.arange(L) / L)
    h = np.add.outer(c, c)
    E = np.fft.fft2(e)
    h[0, 0], E[0, 0] = 1, 0
    return -np.fft.ifft2(E / (k * h + 1 / (2 * n0))).real


def block(L, n0, J, dJ, w, f, therm, nmeas, seed=1, closed=0):
    """A block of w x w towers with J + dJ."""
    j = np.full((L, L), float(J))
    j[:w, :w] += dJ
    r = simulate(L, L, n0, j.ravel(), f, therm, nmeas, 2, seed=seed, opened=4 * closed)
    return {"n": r["n"].mean(0).tolist(), "u": r["usite"].tolist()}


SIZES = ((8, 20000), (12, 10000), (16, 6000))
RUNS = {"scan": ("uniform", [(L, L, J, 1., 4000, m, 1) for L, m in SIZES for J in (1., 1.5, 2., 2.5, 3., 4., 6., 10.)]),
        "closed": ("uniform", [(L, L, J, 1., 4000, m, 1, 2, 1) for L, m in SIZES for J in (2., 3., 4., 6., 10.)]),
        "ties": ("uniform", [(L, L, J, f, 4000, m, 1, 2, c) for L, m in SIZES[:2] for c in (0, 1) for J in (2., 3., 10.) for f in (2., 3., 4., 6., 8., 12.)]),
        "free": ("uniform", [(8, 8, 0., 1., 10000, 40000, 1), (12, 12, 0., 1., 20000, 40000, 1), (16, 16, 0., 1., 30000, 60000, 1)]),
        "turn": ("uniform", [(L, L, J, f, 10000, m, s) for s in (1, 2) for L, m in ((8, 40000), (12, 30000), (16, 20000)) for J, fs in ((10., (1.4, 1.6, 1.8, 2.)), (3., (2.4, 2.7, 3., 3.3))) for f in fs]),
        "lapse": ("uniform", [(12, 12, J, f, 30000, 40000, 1) for J, f in ((1., 1.), (10., 1.), (3., 2.9), (10., 1.8))]),
        "column": ("uniform", [(8, 32, 0., 1., 20000, 40000, 1), (8, 64, 0., 1., 40000, 60000, 1)]
                   + [(12, 48, J, f, 20000, 30000, 1) for J, f in ((1., 1.), (3., 2.8))] + [(12, 48, J, f, 20000, 20000, 1) for J, f in ((2.5, 2.8), (3.5, 2.8))]),
        "block": ("block", [(12, 48, 1., d, 4, 1., 10000, 30000, s) for s in (1, 2) for d in (.1, -.1)] + [(12, 48, 3., d, 4, 2.8, 10000, 30000, s) for s in (1, 2, 3) for d in (.5, -.5)]),
        "large": ("uniform", [(24, 24, J, f, 15000, 20000, s) for s in (1,) for J, f in ((10., 1.6), (10., 1.7), (10., 1.8), (3., 2.7), (3., 2.8), (3., 2.9))])}


def work(job):
    t = time.time()
    f, a = job
    return dict(globals()[f](*a), job=[f, list(a)], sec=round(time.time() - t))


def many(name, jobs=None, cores=2):
    import multiprocessing as mp
    lib()
    path = os.path.join(HERE, "results_towers.json")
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


# --- tests -----------------------------------------------------------------------------------------------------------------
def matchings(n, m):
    """Order-keeping matchings of two rings with colours i % 2 and (j + 1) % 2; only unlike colours are matched."""
    out = [()]
    for k in range(1, min(n, m) + 1):
        for a in itertools.combinations(range(n), k):
            for b in itertools.combinations(range(m), k):
                for r in range(k):
                    p = tuple((a[i], b[(i + r) % k]) for i in range(k))
                    if all(i % 2 != (j + 1) % 2 for i, j in p):
                        out.append(p)
    return out


def test_small():
    """Two towers joined in x or in y, and four towers in a square, against all spaces by brute force."""
    J, f = 1.2, .8
    for X, Y, top, V0, alpha in ((2, 1, 8, 2, .2), (1, 2, 8, 2, .2), (2, 2, 12, 3, .22)):
        T, w = X * Y, {}
        pairs = [(0, 1, 0 if X == 2 else 1)] if T == 2 else [(0, 1, 0), (2, 3, 0), (0, 2, 1), (1, 3, 1)]
        for n in itertools.product((2, 4, 6), repeat=T):
            if sum(n) > top:
                continue
            off = np.cumsum((0,) + n)
            # colours: tower (x, y), cube k has colour x + y + k; matchings() assumes that the second tower is the odd one
            z = k0 = 0.
            M = bond(J, 2)
            # contract each tower with its states, summing matchings side by side
            tab = []
            for a, b, d in pairs:
                B = f * bond(J, d)
                t = np.zeros((3,) * (n[a] + n[b]))
                tk = np.zeros_like(t)
                for p in matchings(n[a], n[b]):
                    v = np.ones_like(t)
                    for i, j in p:
                        sh = [1] * v.ndim
                        sh[i] = sh[n[a] + j] = 3
                        v = v * B.reshape(sh)
                    t += v
                    tk += v * len(p)
                tab.append((t, tk))
            idx = [chr(97 + i) for i in range(off[-1])]
            terms, ops = [], []
            for t in range(T):
                for i in range(n[t]):
                    terms.append(idx[off[t] + i] + idx[off[t] + (i + 1) % n[t]])
                    ops.append(M)
            st = ["".join(idx[off[a]:off[a] + n[a]]) + "".join(idx[off[b]:off[b] + n[b]]) for a, b, _ in pairs]
            g = lambda x: float(np.einsum(",".join(terms + st) + "->", *ops, *x, optimize="greedy"))
            s = np.exp(-alpha * (sum(n) - V0) ** 2) / np.prod(n)
            w[n] = s * g([t[0] for t in tab]), s * g([tab[0][1]] + [t[0] for t in tab[1:]])
        r = simulate(X, Y, 2, J, f, 0, 400000 if T == 2 else 1000000, 2, alpha, 5, 3, np.exp(2 * alpha * (V0 - 2 * T)))
        n = r["n"].reshape(-1, T)
        ok = n.sum(1) <= top
        assert ok.mean() > .2, ok.mean()
        Z = sum(v[0] for v in w.values())
        tot = [0, 0]
        for a, v in w.items():
            e = (n[ok] == np.array(a)).all(1)
            p, dp = blocks(e, 40)
            assert abs(p - v[0] / Z) < 5 * dp + 1e-3, (X, Y, a, p, dp, v[0] / Z)
            tot[0] += v[1] / Z
        if T == 2:
            k, dk = blocks(r["k"][ok].sum(1), 40)
            assert abs(k - tot[0]) < 5 * dk + 2e-3, ("matches", k, dk, tot[0])


def test_closed():
    """Four towers in a square with the rule that walks around the edge close, by brute force over all matchings."""
    J, f, alpha, V0, top = 1.2, 3., .22, 3, 10
    M, B = bond(J, 2), [f * bond(J, d) for d in (0, 1)]
    w = {}
    for n in itertools.product((2, 4), repeat=4):
        if sum(n) > top:
            continue
        off = np.cumsum((0,) + n)
        tot = 0.
        lists = [[(p, dict(p), {j: i for i, j in p}) for p in matchings(n[a], n[b])] for a, b in ((0, 1), (1, 3), (2, 3), (0, 2))]
        for A in lists[0]:
            for C in lists[1]:
                for E in lists[2]:
                    for G in lists[3]:
                        bad = False
                        # walks 0 -> 1 -> 3 -> 2 -> 0 and its shifted starts: follow four steps from every cube, both ways
                        fwd = [A[1], C[1], E[2], G[2]]
                        for st in range(4):
                            for i in range(n[(0, 1, 3, 2)[st]]):
                                x = i
                                for k in range(4):
                                    x = fwd[(st + k) % 4].get(x)
                                    if x is None:
                                        break
                                if x is not None and x != i:
                                    bad = True
                        if bad:
                            continue
                        terms, ops = [], []
                        for t in range(4):
                            for i in range(n[t]):
                                terms.append((off[t] + i, off[t] + (i + 1) % n[t]))
                                ops.append(M)
                        for (p, _, _), a, b, d in ((A, 0, 1, 0), (C, 1, 3, 1), (E, 2, 3, 0), (G, 0, 2, 1)):
                            for i, j in p:
                                terms.append((off[a] + i, off[b] + j))
                                ops.append(B[d])
                        key = tuple(sorted(zip(terms, [0 if o is M else 1 if o is B[0] else 2 for o in ops])))
                        if key not in _memo:
                            _memo[key] = float(np.einsum(",".join("".join(chr(97 + k) for k in t) for t in terms) + "->", *ops, optimize="greedy"))
                        tot += _memo[key]
        w[n] = tot * np.exp(-alpha * (sum(n) - V0) ** 2) / np.prod(n)
    r = simulate(2, 2, 2, J, f, 0, 1000000, 2, alpha, 7, 7, np.exp(2 * alpha * (V0 - 8)))
    n = r["n"].reshape(-1, 4)
    ok = n.sum(1) <= top
    assert ok.mean() > .2 and r["closed"] == 1, (ok.mean(), r["closed"])
    Z = sum(w.values())
    for a, v in w.items():
        p, dp = blocks((n[ok] == np.array(a)).all(1), 40)
        assert abs(p - v / Z) < 5 * dp + 1e-3, (a, p, dp, v / Z)


_memo = {}


def test_flat():
    """With very strong ties the space is the flat lattice: violated bonds at J = 1 against a direct run there."""
    L, rng = 6, np.random.default_rng(0)
    a = simulate(L, L, L, 1., 1e7, 500, 4000, alpha=5.)                      # no cube can be added: V stays at L^3
    assert (a["k"].mean(0) / a["V"].mean() > .999).all() and a["closed"] > .99
    s = rng.integers(0, 3, (L, L, L))
    par = np.add.outer(np.add.outer(np.arange(L), np.arange(L)), np.arange(L)) % 2
    us = []
    for sw in range(6000):
        for c in (0, 1):
            E = np.zeros((3, L, L, L))
            for ax in range(3):
                for d in (1, -1):
                    nb = np.roll(s, d, ax)
                    for k in range(3):
                        if k != ax:
                            E[k] += nb == k
            p = np.exp(-E).cumsum(0)
            k = (rng.random((L, L, L)) * p[2] > p).sum(0)
            s = np.where(par == c, k, s)
        if sw >= 500:
            us.append(sum(((np.roll(s, 1, ax) == s) & (s != ax)).sum() for ax in range(3)) / L ** 3)
    (x, dx), (y, dy) = blocks(a["u"] / a["V"]), blocks(us)
    assert abs(x - y) < 4 * np.hypot(dx, dy), (x, dx, y, dy)


if __name__ == "__main__":
    if "--tests" in sys.argv:
        for name, f in list(globals().items()):
            if name.startswith("test_"):
                f()
                print("ok  ", name)
    elif "--run" in sys.argv:
        for r in many(sys.argv[sys.argv.index("--run") + 1]):
            print(r["job"], r["sec"], "s", flush=True)
