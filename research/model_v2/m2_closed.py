"""
m2_closed.py -- model_v2, stage T3b: the lapse on the plane with every side closed, so that no weight is put in by hand (PLAN.md, Section 7).

  python3 research/model_v2/m2_closed.py --tests       1 min
  python3 research/model_v2/m2_closed.py --run NAME    results_closed.json, resumes
"""
import itertools
import os
import sys

import numpy as np

import m2_towers as T

T.OUT = os.path.join(T.HERE, "results_closed.json")


def ring(n):
    """Coverings of a ring of n sides by sides that go across and pairs (i, i + 1): a list of (sides across, lower sides of the pairs)."""
    out = []
    for lows in itertools.chain.from_iterable(itertools.combinations(range(n), q) for q in range(n // 2 + 1)):
        used = [x for i in lows for x in (i, (i + 1) % n)]
        if len(set(used)) == len(used):
            out.append((tuple(i for i in range(n) if i not in used), lows))
    return out


def links(n, m, ca, cb):
    """All ways to join or close the facing sides of two rings: (pairs across, closed in the first, closed in the second)."""
    out = []
    for (ta, la), (tb, lb) in itertools.product(ring(n), ring(m)):
        k = len(ta)
        if k != len(tb):
            continue
        if k == 0:
            if (ca + la[0] + cb + lb[0]) % 2:
                out.append(((), la, lb))
            continue
        for r in range(k):
            p = tuple((ta[i], tb[(i + r) % k]) for i in range(k))
            if all((ca + i + cb + j) % 2 for i, j in p):
                out.append((p, la, lb))
    return out


def exact(per, J, nmax):
    """2 x 2 towers: for every shape with at most nmax cubes, [Z, Z <matches>, Z <D>] / prod n."""
    J = np.broadcast_to(np.asarray(J, float), 4)
    L = [(0, 1, 0), (2, 3, 0), (0, 2, 1), (1, 3, 1)] + ([(1, 0, 0), (3, 2, 0), (2, 0, 1), (3, 1, 1)] if per else [])
    col = [0, 1, 1, 0]
    res = {}
    for shape in itertools.product((2, 4, 6), repeat=4):
        if sum(shape) > nmax:
            continue
        S = np.stack(np.meshgrid(*[np.arange(3, dtype=np.int8)] * sum(shape), indexing="ij"), -1).reshape(-1, sum(shape))
        off = np.cumsum((0,) + shape)
        bad = lambda a, b, ax: ((S[:, a] == S[:, b]) & (S[:, a] != ax)).astype(float)
        d = sum(bad(off[t] + i, off[t] + (i + 1) % shape[t], 2) for t in range(4) for i in range(shape[t]))
        w, k, dl = np.exp(-sum(J[t] * bad(off[t] + i, off[t] + (i + 1) % shape[t], 2) for t in range(4) for i in range(shape[t]))), 0., d
        for a, b, ax in L:
            z = zk = zd = 0.
            for p, la, lb in links(shape[a], shape[b], col[a], col[b]):
                v = sum((bad(off[a] + i, off[b] + j, ax) for i, j in p), np.zeros(len(S)))
                own = [sum((bad(off[t] + i, off[t] + (i + 1) % shape[t], ax) for i in l), np.zeros(len(S))) for t, l in ((a, la), (b, lb))]
                x = np.exp(-(J[a] + J[b]) / 2 * v - J[a] * own[0] - J[b] * own[1])
                v = v + own[0] + own[1]
                z, zk, zd = z + x, zk + x * len(p), zd + x * v
            w, k, dl = w * z, k + zk / z, dl + zd / z
        res[shape] = np.array([w.sum(), (w * k).sum(), (w * dl).sum()]) / (np.prod(shape) * 3. ** sum(shape))
    return res


def point(L, n0, J, therm, nmeas, every, seed, ordered=0, matter=1):
    return T.point(L, n0, J, 1., therm, nmeas, every, seed, ordered, matter, code="closed")


def series(L, n0, J, therm, nmeas, every, seed, ordered=0):
    """One long run near the critical point.  The series go to cache/, for reweighting in J."""
    mu = T.right_mu(J, 1., code="closed")
    r = T.simulate(L, L, n0, J, 1., therm, nmeas, every, seed=seed, ordered=bool(ordered), mu=mu, code="closed")
    qs, A = T.shells(r["n"])
    F = (abs(r["Qx"][:, 2]) ** 2 + abs(r["Qy"][:, 2]) ** 2) / 2
    name = "crit_%d_%d_%g_%d_%d.npz" % (L, n0, J, seed, ordered)
    np.savez_compressed(os.path.join(T.HERE, "cache", name), V=r["V"], D=r["D"], M=r["M"], F=F, k=r["k"], A=A[:, :6], q2=qs[:6])
    m = r["M"][:, 2] / r["V"]
    return {"file": name, "V": float(r["V"].mean() / (L * L * n0)), "mu": r["acc"][2], "U": float((m ** 4).mean() / (m ** 2).mean() ** 2), "tau_m2": T.tau(m ** 2), "tau_m": T.tau(m), "tau_lapse": T.tau(A[:, 0])}


S = ((8, 3000, 8000), (16, 3000, 3000), (32, 2500, 1200))
RUNS = {"free": [(8, 16, 0., 3000, 20000, 4, 1, 0, 0), (8, 32, 0., 3000, 20000, 4, 1, 0, 0), (16, 32, 0., 3000, 6000, 4, 1, 0, 0), (16, 64, 0., 3000, 4000, 4, 1, 0, 0)],
        "scan": [(L, 2 * L, J, t, m, 4, 1, 0) for L, t, m in S[:2] for J in (.5, 1., 1.5, 2., 2.5, 3., 4., 6., 10., 20.)],
        "crit": [(32, 64, 2.85, 2500, 8000, 2, 2, 1)] + [(L, 2 * L, J, t, m, 2, 1, 0) for L, t, m in ((32, 2500, 8000), (24, 2500, 10000), (16, 2000, 20000), (12, 2000, 30000), (8, 2000, 50000)) for J in (2.85, 2.95, 2.75)],
        "crit_tall": [(L, 4 * L, J, t, m, 2, 1, 0) for L, t, m in ((24, 2500, 9000), (16, 2000, 16000), (12, 2000, 25000), (8, 2000, 40000)) for J in (2.85, 2.95, 2.75, 2.65)]}


def many(name, jobs=None):
    T.lib("closed")
    T.POINT = series if name.startswith("crit") else point
    yield from T.many(name, jobs or RUNS[name])


def test_closed(n=300000, seeds=(3, 4)):
    """T0b: every shape of 2 x 2 towers up to 12 cubes against the exact sum."""
    for per, J, mu in ((False, 1.3, -.3), (True, 1.3, -.3), (True, 3., -.3), (True, (.6, 2.4, 1.2, 3.), -.3)):
        nmax, al = 12, .1
        ex = {s: v * np.exp(mu * sum(s) - al * (sum(s) - 8) ** 2) for s, v in exact(per, J, nmax).items()}
        Z = sum(v[0] for v in ex.values())
        for seed in seeds:
            r = T.simulate(2, 2, 2, J, 1., 0, n, 6, alpha=al, seed=seed, per=per, mu=mu, code="closed")
            m = r["n"].reshape(n, 4)
            ok = m.sum(1) <= nmax
            code, K, D, dev = m @ np.array([1000, 100, 10, 1]), r["k"].sum(1), r["D"], []
            for s, v in ex.items():
                if v[0] / Z * n < 1000:
                    continue
                hit = code == s[0] * 1000 + s[1] * 100 + s[2] * 10 + s[3]
                for y, e in ((hit, v[0]), (hit * K, v[1]), (hit * D, v[2])):
                    b = np.array([q.sum() / o.sum() for q, o in zip(np.array_split(y, 50), np.array_split(ok, 50))])
                    dev.append((b.mean() - e / Z) / (b.std(ddof=1) / 50 ** .5))
            dev = np.array(dev)
            print(f"     {'periodic' if per else 'open'}, J = {J}, seed {seed}: {len(dev) // 3} shapes, {ok.mean():.2f} of the time, largest deviation {abs(dev).max():.1f} sigma, mean square {(dev ** 2).mean():.2f}")
            assert ok.mean() > .2 and abs(dev).max() < 5


if __name__ == "__main__":
    if "--tests" in sys.argv:
        test_closed()
        print("ok   test_closed")
    elif "--run" in sys.argv:
        for r in many(sys.argv[sys.argv.index("--run") + 1]):
            print(r["job"], r["sec"], "s", flush=True)
