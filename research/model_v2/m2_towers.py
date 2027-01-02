"""
m2_towers.py -- model_v2, stages T0 to T3: a lapse that fluctuates over the plane (PLAN.md).

  python3 research/model_v2/m2_towers.py --tests       needs gcc; 1 min
  python3 research/model_v2/m2_towers.py --run NAME    results in results_towers.json, resumes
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
OUT = os.path.join(HERE, "results_towers.json")


def lib(name="towers"):
    src, so = os.path.join(HERE, "c", name + ".c"), os.path.join(HERE, "cache", name + ".so")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src):
        os.makedirs(os.path.dirname(so), exist_ok=True)
        tmp = so + str(os.getpid())
        subprocess.run(["gcc", "-O3", "-march=native", "-shared", "-fPIC", "-o", tmp, src, "-lm"], check=True)
        os.replace(tmp, so)
    return ctypes.CDLL(so)


def simulate(Lx, Ly, n0, J, f=1., therm=1000, nmeas=1000, every=2, alpha=None, seed=1, per=True, frozen=False, ordered=False, matter=True, mu=-.5, code="towers"):
    """J: a number or one for each tower.  alpha: by default the volume is held to about half the square root of V0.  mu: start near the right value (point() finds it on a small lattice),
    or the volume runs away while mu is tuned."""
    N = Lx * Ly
    alpha = alpha or .5 / max(4., .5 * (N * n0) ** .5) ** 2
    Js = np.ascontiguousarray(np.broadcast_to(np.asarray(J, float), N).copy())
    out, acc = np.zeros((nmeas, 19 + 2 * N)), np.zeros(4)
    p = lambda a: a.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    D = ctypes.c_double
    lib(code).run(Lx, Ly, n0, 3 if matter else 1, p(Js), D(f), D(alpha), therm, nmeas, every, int(per), int(frozen), int(ordered), D(mu), ctypes.c_uint64(seed), p(out), p(acc))
    assert acc[3] == 0, "a tower outgrew its block"
    return {"V": out[:, 0], "k": out[:, 1:3], "D": out[:, 3], "M": out[:, 4:7], "Qx": out[:, 7:10] + 1j * out[:, 10:13], "Qy": out[:, 13:16] + 1j * out[:, 16:19],
            "n": out[:, 19:19 + N].reshape(nmeas, Ly, Lx), "u": out[:, 19 + N:].reshape(nmeas, Ly, Lx), "acc": acc.tolist()}


def jack(f, n, nb=20):
    """Value and jackknife error of f(mask) over nb blocks of n measurements."""
    b = np.arange(n) * nb // n
    full = np.asarray(f(np.ones(n, bool)))
    jk = np.array([f(b != i) for i in range(nb)])
    return full, np.sqrt((nb - 1) * ((jk - jk.mean(0)) ** 2).mean(0))


def tau(x):
    """Integrated autocorrelation time in measurements (1/2 for independent ones), window of 6 tau."""
    x = np.asarray(x, float) - np.mean(x)
    F = np.fft.rfft(x, 2 * len(x))
    c = np.fft.irfft(abs(F) ** 2)[:len(x)]
    if c[0] <= 0:
        return 0.
    t = np.cumsum(c / c[0]) - .5
    w = np.nonzero(np.arange(len(x)) > 6 * t)[0]
    return float(t[w[0]] if len(w) else t[-1])


def shells(n):
    """|n_q|^2 (4 - 2 cos qx - 2 cos qy) / mean n for the waves of the plane: 1 / kappa for each measurement, in shells of equal lattice q^2."""
    T, Ly, Lx = n.shape
    a = abs(np.fft.fft2(n)) ** 2 / (Lx * Ly)
    h = (2 - 2 * np.cos(2 * np.pi * np.arange(Ly) / Ly))[:, None] + (2 - 2 * np.cos(2 * np.pi * np.arange(Lx) / Lx))[None]
    key = np.round(h, 8)
    qs = np.unique(key)[1:]
    return qs, np.stack([(a * h)[:, key == q].mean(1) for q in qs], 1) / n.mean()


def measure(r, keep=8):
    n, V = r["n"], r["V"]
    T, Ly, Lx = n.shape
    w = np.exp(2j * np.pi * np.arange(3) / 3)
    phi2 = abs(r["M"] @ w) ** 2 / V ** 2
    F = (abs(r["Qx"] @ w) ** 2 + abs(r["Qy"] @ w) ** 2) / 2 / V
    M, Q = r["M"] / V[:, None], (abs(r["Qx"]) ** 2 + abs(r["Qy"]) ** 2) / 2 / V[:, None]
    xi = lambda chi, F: np.sqrt(max(chi / F - 1, 0)) / (2 * np.sin(np.pi / Lx)) / Lx
    qs, A = shells(n)
    jk = lambda f: [np.asarray(x).tolist() for x in jack(f, T)]
    out = {"V": V.mean(), "matched": jk(lambda m: r["k"][m].sum() / V[m].sum() / 2), "D": jk(lambda m: r["D"][m].sum() / V[m].sum()),
           "chi": jk(lambda m: (V * phi2)[m].mean()), "U": jk(lambda m: (phi2[m] ** 2).mean() / phi2[m].mean() ** 2),
           "xi": jk(lambda m: xi((V * phi2)[m].mean(), F[m].mean())),
           "chi_s": jk(lambda m: (V[:, None] * M ** 2)[m].mean(0)), "xi_s": jk(lambda m: [xi((V * M[:, s] ** 2)[m].mean(), Q[m, s].mean()) for s in range(3)]),
           "q2": qs[:keep].tolist(), "inv": jk(lambda m: A[m][:, :keep].mean(0)), "spread": jk(lambda m: n[m].std() / n[m].mean()),
           "tau_lapse": tau(A[:, 0]), "tau_chi": tau(phi2), "acc": r["acc"],
           "halves": [[float((V * phi2)[i].mean()), float(1 / A[i, 0].mean())] for i in np.array_split(np.arange(T), 2)]}
    return out


def kappa(rows, shells=4):
    """Weighted stiffness over the longest shells of several runs, with its error."""
    x = np.array([a for r in rows for a in r["inv"][0][:shells]])
    w = np.array([a ** -2 for r in rows for a in r["inv"][1][:shells]])
    m = (x * w).sum() / w.sum()
    return 1 / m, w.sum() ** -.5 * max(1, np.sqrt((w * (x - m) ** 2).sum() / (len(x) - 1))) / m ** 2


def right_mu(J, f, matter=True, L=8, n0=16, code="towers"):
    """The chemical potential at which a small lattice keeps its volume.  It does not depend on the size."""
    mu = -2.
    for seed in (1, 2, 3):
        r = simulate(L, L, n0, J, f, 1500, 500, 2, seed=seed, matter=matter, mu=mu, code=code)
        mu = r["acc"][2] - 2 * (.5 / max(4., .5 * (L * L * n0) ** .5) ** 2) * (r["V"].mean() - L * L * n0)
    return mu


def point(L, n0, J, f, therm, nmeas, every, seed, ordered=0, matter=1, code="towers"):
    """One run.  It is refused if the volume is off by more than 2% on average or 3% in either half (v2's first runs were, unseen)."""
    r = simulate(L, L, n0, J, f, therm, nmeas, every, seed=seed, ordered=bool(ordered), matter=bool(matter), mu=right_mu(J, f, bool(matter), code=code), code=code)
    v = r["V"] / (L * L * n0)
    h = [float(x.mean()) for x in np.array_split(v, 2)]
    good = abs(v.mean() - 1) < .02 and max(abs(x - 1) for x in h) < .03
    return dict(measure(r), volume=h, good=bool(good))


# (L, n0, J, f, therm, measurements, sweeps between them, seed, ordered start, matter)
S = ((8, 3000, 8000), (16, 3000, 3000), (32, 2500, 1200))
RUNS = {"one": [(L, 2 * L, J, 1., t, m, 4, 1 + o, o) for L, t, m in S[::-1] for J, o in ((20., 0), (20., 1), (10., 0), (5., 0), (3., 0), (1., 0)) if L < 32 or J in (5., 20.)],
        "ties": [(L, 2 * L, J, f, t, m, 4, 1, 0) for L, t, m in S for J, fs in ((10., (1.25, 1.5, 1.6, 1.7, 1.8, 2.)), (3., (2., 2.2, 2.4, 2.6, 2.8, 3.))) for f in fs if L < 32 or f not in (2., 3.)],
        "ordered": [(32, 64, 10., f, 2500, 1200, 4, 2, 1) for f in (1.4, 1.5, 1.6, 1.7)]}


POINT = point                                                             # m2_closed.py puts its own here


def work(job):
    t = time.time()
    return dict(POINT(*job), job=list(job), sec=round(time.time() - t, 1))


def many(name, jobs=None, cores=2):
    import multiprocessing as mp
    lib()
    load = lambda: json.load(open(OUT)) if os.path.exists(OUT) else {}
    done = [x["job"] for x in load().get(name, [])]
    todo = [a for a in (jobs or RUNS[name]) if json.loads(json.dumps(a)) not in done]
    with mp.get_context("fork").Pool(cores) as pool:
        for r in pool.imap_unordered(work, todo, chunksize=1):
            D = load()
            D.setdefault(name, []).append(json.loads(json.dumps(r, default=float)))
            json.dump(D, open(OUT, "w"))
            yield r


# --- tests -------------------------------------------------------------------------------------------------------------------
def matchings(n, m, ca, cb):
    """Order-keeping matchings of two rings with colours (ca + i) % 2 and (cb + j) % 2."""
    out = [()]
    for k in range(1, min(n, m) + 1):
        for a in itertools.combinations(range(n), k):
            for b in itertools.combinations(range(m), k):
                for r in range(k):
                    p = tuple((a[i], b[(i + r) % k]) for i in range(k))
                    if all((ca + i + cb + j) % 2 for i, j in p):
                        out.append(p)
    return out


def exact(per, J, f, nmax):
    """2 x 2 towers: for every shape (n_1..n_4) with at most nmax cubes, [Z, Z <matches>, Z <D>] / prod n, by summing over all directors and matchings."""
    links = [(0, 1, 0), (2, 3, 0), (0, 2, 1), (1, 3, 1)] + ([(1, 0, 0), (3, 2, 0), (2, 0, 1), (3, 1, 1)] if per else [])
    col = [0, 1, 1, 0]
    res = {}
    for shape in itertools.product((2, 4, 6), repeat=4):
        if sum(shape) > nmax:
            continue
        S = np.stack(np.meshgrid(*[np.arange(3, dtype=np.int8)] * sum(shape), indexing="ij"), -1).reshape(-1, sum(shape))
        off = np.cumsum((0,) + shape)
        d = np.zeros(len(S))
        for t in range(4):
            for i in range(shape[t]):
                a, b = S[:, off[t] + i], S[:, off[t] + (i + 1) % shape[t]]
                d += (a == b) & (a != 2)
        w, k, dl = np.exp(-J * d), 0., d
        for a, b, ax in links:
            z = zk = zd = 0.
            for p in matchings(shape[a], shape[b], col[a], col[b]):
                v = sum((((S[:, off[a] + i] == S[:, off[b] + j]) & (S[:, off[a] + i] != ax)).astype(float) for i, j in p), np.zeros(len(S)))
                x = f ** len(p) * np.exp(-J * v)
                z, zk, zd = z + x, zk + x * len(p), zd + x * v
            w, k, dl = w * z, k + zk / z, dl + zd / z
        g = np.prod(shape) * 3. ** sum(shape)
        res[shape] = np.array([w.sum(), (w * k).sum(), (w * dl).sum()]) / g
    return res


def test_small(n=300000, seeds=(3, 4)):
    """(a) of T0: every shape of 2 x 2 towers up to 12 cubes against the exact sum."""
    for per, J, f, mu in ((False, 1.3, .8, -.8), (True, 1.3, .8, -1.6), (True, 2.5, 3., -3.2)):
        nmax, al = 12, .1
        ex = exact(per, J, f, nmax)
        ex = {s: v * np.exp(mu * sum(s) - al * (sum(s) - 8) ** 2) for s, v in ex.items()}
        Z = sum(v[0] for v in ex.values())
        for seed in seeds:
            r = simulate(2, 2, 2, J, f, 0, n, 6, alpha=al, seed=seed, per=per, mu=mu)
            m = r["n"].reshape(n, 4)
            ok = m.sum(1) <= nmax
            code, K, D = m @ np.array([1000, 100, 10, 1]), r["k"].sum(1), r["D"]
            dev = []
            for s, v in ex.items():
                if v[0] / Z * n < 1000:                                  # too rare to have an error bar
                    continue
                hit = code == s[0] * 1000 + s[1] * 100 + s[2] * 10 + s[3]
                for y, e in ((hit, v[0]), (hit * K, v[1]), (hit * D, v[2])):
                    b = np.array([q.sum() / o.sum() for q, o in zip(np.array_split(y, 50), np.array_split(ok, 50))])   # a ratio: only shapes that were listed count
                    dev.append((b.mean() - e / Z) / (b.std(ddof=1) / 50 ** .5))
            dev = np.array(dev)
            print(f"     {'periodic' if per else 'open'}, J = {J}, f = {f}, seed {seed}: {len(dev) // 3} shapes, {ok.mean():.2f} of the time, largest deviation {abs(dev).max():.1f} sigma, mean square {(dev ** 2).mean():.2f}")
            assert ok.mean() > .2 and abs(dev).max() < 5


def test_flat():
    """(b) of T0: perfect frozen matchings are the flat lattice; D per cube against v1's sampler."""
    sys.path.insert(0, os.path.join(HERE, "..", "model_v1"))
    import m1_director as M
    for J in (1., 1.444, 2.5):
        a = simulate(8, 8, 8, J, therm=1000, nmeas=4000, every=3, frozen=True)
        x, w = a["D"] / a["V"], np.exp(2j * np.pi * np.arange(3) / 3)
        y = M.simulate(0, 8, J, 1000, 20000, 2)
        p, q = abs(a["M"] @ w) ** 2 / 512 ** 2, y[:, 1] ** 2 + y[:, 2] ** 2
        for name, u, v in (("D", x, y[:, 0]), ("order^2", p, q)):
            e = np.hypot(*[np.array([t.mean() for t in np.array_split(z, 20)]).std(ddof=1) / 20 ** .5 for z in (u, v)])
            print(f"     J = {J}: {name} {u.mean():.5f} here, {v.mean():.5f} in v1, error {e:.5f}")
            assert abs(u.mean() - v.mean()) < 5 * e


if __name__ == "__main__":
    if "--tests" in sys.argv:
        for name, g in list(globals().items()):
            if name.startswith("test_"):
                g()
                print("ok  ", name)
    elif "--run" in sys.argv:
        for r in many(sys.argv[sys.argv.index("--run") + 1]):
            print(r["job"], r["sec"], "s", flush=True)
