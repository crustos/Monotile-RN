"""S7b: directors on histories of even spaces whose shape is free.  See PLAN.md, S7b, and c/causal.c.

python3 m1_causal.py --tests          (about a minute; compiles c/causal.c)
python3 m1_causal.py --run NAME ...   (NAME in RUNS; writes results_causal.json)"""
import collections
import itertools
import json
import math
import os
import subprocess
import sys
import threading
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import m1_even as E
import m1_hist as H

EXE = os.path.join(E.CACHE, "causal")
COL = ("n", "V", "hinges", "h2", "k2", "kmax", "D", "mx", "my", "distance", "acc_swap", "acc_pair", "mu", "T")


def build():
    os.makedirs(E.CACHE, exist_ok=True)
    src = os.path.join(E.HERE, "c", "causal.c")
    if not os.path.exists(EXE) or os.path.getmtime(EXE) < os.path.getmtime(src):
        subprocess.run(["gcc", "-O3", "-march=native", "-o", EXE, src, "-lm"], check=True)


def run(box, n0, gam, J, therm, meas, every, seed, dump=0, nmin=2, nmax=None, eps=None, mu=None, melt=0):
    build()
    a = [*box, n0, gam, J, therm, meas, every, seed, dump, nmin, nmax or 4 * n0, 0.25 / n0 if eps is None else eps] + ([] if mu is None and not melt else ["tune" if mu is None else mu]) + ([melt] if melt else [])
    out = subprocess.run([EXE, *map(str, a)], capture_output=True, text=True)
    if out.returncode:
        raise RuntimeError(out.stdout[-200:])
    return [[float(x) for x in l.split()] for l in out.stdout.splitlines()]


def unpack(row):
    n, h = int(row[0]), int(row[0]) // 2
    r = [int(x) for x in row[1:]]
    P = tuple(tuple(r[c * h:c * h + h]) for c in range(6))
    r = r[6 * h:]
    return P, tuple(r[:n]), tuple(tuple(r[(k + 1) * n:(k + 2) * n]) for k in range(3))


def canon(P, o, t=None):
    """A code of the space that does not depend on the names of the cubes, and the number of its symmetries."""
    h = len(P[0])
    inv = [[0] * h for _ in range(6)]
    for c in range(6):
        for w in range(h):
            inv[c][P[c][w]] = w
    best, sym = None, 0
    for r in range(h):                                                     # start from each white cube; the names of the sides fix the rest
        num, order = {r: 0}, [r]
        for x in order:
            for c in range(6):
                y = h + P[c][x] if x < h else inv[c][x - h]
                if y not in num:
                    num[y] = len(order)
                    order.append(y)
        code = tuple((o[0][x], o[1][x], o[2][x], 0 if t is None else t[x], *(num[h + P[c][x] if x < h else inv[c][x - h]] for c in range(6))) for x in order)
        if best is None or code < best:
            best, sym = code, 1
        elif code == best:
            sym += 1
    return best, sym


def ends(P, o):
    """The sides that meet at the first vertex, and how far the last one lies from it on the flat lattice.  No move changes either."""
    cell, h = H.fold(P, o), len(P[0])
    start = end = None
    for x in range(2 * h):
        early, late = (tuple(1 - o[a][x] if k == 0 else o[a][x] for a in range(3)) for k in (0, 1))
        for bits, what in ((early, 0), (late, 1)):                         # the earliest and the latest corner of x: is it the first or last vertex?
            C = (bits[0], 2 + bits[1], 4 + bits[2])
            comp = next(c for c in H.components(P, C) if x in c)
            if all((o[a][y] != bits[a]) == (what == 0) for y in comp for a in range(3)):
                if what == 0:
                    start = (bits, cell[x])
                else:
                    end = tuple(q + 1 for q in cell[x])
    return start[0], tuple(e - q for e, q in zip(end, start[1]))


def every_history(h, box):
    """All closed connected even spaces of 2h cubes with a time that obey the causal rule and are homology spheres, with the ends of the box.  Brute force."""
    perms = list(itertools.permutations(range(h)))
    out = {}
    for rest in itertools.product(perms, repeat=5):
        P = (tuple(range(h)),) + rest                                      # names of the black cubes chosen by the first matching
        lab = list(range(h))
        for c in range(1, 6):
            for w in range(h):
                a, b = lab[w], lab[P[c][w]]
                if a != b:
                    lab = [a if x == b else x for x in lab]
        if len(set(lab)) > 1:
            continue
        sheets = []                                                        # one bit for each sheet across each axis
        for a in range(3):
            par = list(range(2 * h))

            def find(x):
                while par[x] != x:
                    x = par[x]
                return x
            for c in range(6):
                if c // 2 != a:
                    for w in range(h):
                        par[find(w)] = find(h + P[c][w])
            roots = sorted({find(x) for x in range(2 * h)})
            sheets.append([[roots.index(find(x)) for x in range(2 * h)], len(roots)])
        if not all(all(E.vertices(P, a, 2 + b, 4 + c)[1]) for a in (0, 1) for b in (0, 1) for c in (0, 1)) or E.betti1(P):
            continue
        for bits in itertools.product(*(itertools.product((0, 1), repeat=s[1]) for s in sheets)):
            o = tuple(tuple(bits[a][i] for i in sheets[a][0]) for a in range(3))
            if H.poles(P, o) == (1, 1) and ends(P, o) == ((0, 0, 0), tuple(box)):
                code, sym = canon(P, o)
                out[code] = (P, o, sym)
    return out


def compare(box, nmax, gam, mu, J, seed, sweeps=1500000):
    data = [unpack(r) for r in run(box, 8, gam, J, 1000, sweeps, 5, seed, 1, 2, nmax, 0.0, mu)]
    got = collections.Counter(canon(P, o, t if J else None)[0] for P, t, o in data)
    w, spaces = {}, collections.Counter()
    for h in range(1, nmax // 2 + 1):
        for code, (P, o, sym) in every_history(h, box).items():
            spaces[2 * h] += 1
            s = mu * 2 * h + E.weights(P, 0, gam)[1]
            if not J:
                w[code] = 9.0 ** h * math.exp(s) / sym                     # 3 free directors on each cube
                continue
            for t in itertools.product(range(3), repeat=2 * h):
                D = sum(t[a] == t[h + P[c][a]] != c // 2 for c in range(6) for a in range(h))
                ct, st = canon(P, o, t)
                w.setdefault(ct, math.exp(s - J * D) / st)
    Z, N = sum(w.values()), len(data)
    miss = [k for k in w if k not in got and N * w[k] / Z > 20]
    extra = [k for k in got if k not in w]
    reach = {k: x for k, x in w.items() if k in got}
    Z = sum(reach.values())
    dev = [abs(got[k] - N * x / Z) / math.sqrt(N * x / Z) for k, x in reach.items() if N * x / Z > 200]
    print(f"     box {box}, up to {nmax} cubes: spaces {dict(spaces)}, seen {len(got)} of {len(w)}, not seen though expected {len(miss)}, unknown {len(extra)}, "
          f"{len(dev)} tested, largest deviation {max(dev):.1f}, mean square {np.mean(np.square(dev)):.2f}")
    compare.last = (got, w, N, Z)
    return miss, extra, dev


def spread(profile):
    """Time between the quarter and the three-quarter point of the volume: the length of the bulk, which a thin stalk does not touch."""
    c = np.concatenate([[0], np.cumsum(profile)])
    return float(np.interp(0.75 * c[-1], c, np.arange(len(c))) - np.interp(0.25 * c[-1], c, np.arange(len(c))))


def one(a):
    """a = k, n0, gamma, J, seed, therm, meas, every, melt.  Start: two copies of a k x k x k box, T = 3k; melt: first so many sweeps at gamma = 0."""
    k, n0, gam, J, seed, th, me, ev, melt = (*a, 0)[:9]
    r = run((k, k, k), n0, gam, J, th, me, ev, seed, melt=melt)
    m, N = np.array([x[:14] for x in r]), np.array([x[14:] for x in r])
    j, n = len(m) // 2, m[:, 0]
    m2 = m[:, 7] ** 2 + m[:, 8] ** 2
    sp = np.array([spread(q) for q in N])
    d = {c: float(m[:, i].mean()) for i, c in enumerate(COL) if c not in ("mx", "my")}
    peak = N.max(1)
    shift = np.zeros(2 * N.shape[1] + 1)                                   # mean profile about the middle of the bulk
    for q in N:
        c = np.concatenate([[0], np.cumsum(q)])
        mid = int(round(np.interp(0.5 * c[-1], c, np.arange(len(c)))))
        shift[N.shape[1] - mid:2 * N.shape[1] - mid] += q / len(N)
    d.update(k=k, melt=melt, spread_series=[round(float(x), 2) for x in sp[::max(1, len(sp) // 40)]], n0=n0, gam=gam, J=J, seed=seed, sweeps=[th, me], spread=float(sp.mean()), spread_halves=[float(sp[:j].mean()), float(sp[j:].mean())],
             distance_halves=[float(m[:j, 9].mean()), float(m[j:, 9].mean())], peak=float(peak.mean()), nm2=float((n * m2).mean()), m2=float(m2.mean()),
             m4=float((m2 ** 2).mean()), m2_halves=[float(m2[:j].mean()), float(m2[j:].mean())], profile=[round(x, 2) for x in shift.tolist()])
    return d


RUNS = {
    # space alone: how the length of the bulk, the distances and the largest slice grow with the volume, T = 24
    "scale": [(8, n0, g, 0, s, 3000, 2500, 20) for n0 in (256, 512, 1024, 2048) for g in (0, .1, .2, .5, 1, 2) for s in (1, 2, 3)],
    # directors and space together
    "order": [(8, n0, g, J, s, 3000, 2500, 20) for n0 in (256, 512, 1024) for g in (.1, .5) for J in (1, 1.5, 2, 3, 5) for s in (1, 2)],
    # a short time, T = 12, which leaves no room for a stalk: a clean factor of eight in volume
    "short": [(4, n0, g, J, s, 3000, 2500, 20) for n0 in (4096, 2048, 1024, 512) for g in (0, .1, .2) for J in (0, 5) for s in (1, 2)],
    # the test as planned: T grows as n^(1/3); and one long time, T = 24, at three volumes.  Two starts: the box, and one mixed at gamma = 0
    "grow": [(k, n0, g, 0, s, 12000, 8000, 20, m) for g in (.1, .2) for k, n0 in ((4, 512), (5, 1000), (8, 1024), (6, 1728), (8, 2048), (8, 4096))
             for m in (0, 1500) for s in (1, 2)],
    # the same growth with directors
    "growJ": [(k, n0, g, J, s, 6000, 4000, 20, 0) for J in (5, 3) for g in (.1, .2) for k, n0 in ((4, 512), (5, 1000), (6, 1728), (8, 4096)) for s in (1, 2)],
}


LOCK = threading.Lock()


def many(name):
    """Runs what is not yet in results_causal.json and saves after each run, so that it can be stopped and taken up again."""
    build()
    path = os.path.join(E.HERE, "results_causal.json")

    def load():
        return json.load(open(path)) if os.path.exists(path) else {}

    def key(a):
        return [*a, 0][:9]
    if name in ("scale", "order", "short") and name in load():
        return load()[name]                                                # made before runs carried their key
    done = [x["job"] for x in load().get(name, [])]

    def job(a):
        r = {"job": key(a), **one(a)}
        with LOCK:
            d = load()
            d.setdefault(name, []).append(r)
            json.dump(d, open(path + ".new", "w"), indent=0)
            os.replace(path + ".new", path)
    with ThreadPoolExecutor(os.cpu_count()) as ex:
        list(ex.map(job, [a for a in RUNS[name] if key(a) not in done]))
    return load()[name]


def test_all_small():
    """Every history of up to 6 cubes, listed by brute force: the moves reach all of them, no others, with the right weights."""
    for box, nmax, gam, mu, J in (((1, 1, 1), 6, 0.1, -1.5, 0), ((1, 1, 1), 4, 0.1, -1.5, 0.8), ((2, 1, 1), 6, 0.2, -1.5, 0)):
        miss, extra, dev = compare(box, nmax, gam, mu, J, 1)
        assert not miss and not extra and max(dev) < 5


def test_long():
    """After long runs: one first and one last vertex, the rule, the topology, the fold; V - n and T as at the start."""
    for J, gam in ((0, 0), (2, 0.1)):
        a = run((4, 4, 3), 150, gam, J, 2000, 400, 40, 3)
        assert len({x[1] - x[0] for x in a}) == 1 and {x[13] for x in a} == {11}
        for r in run((4, 4, 3), 150, gam, J, 2000, 400, 80, 3, 1):
            P, _, o = unpack(r)
            assert H.poles(P, o) == (1, 1) and E.betti1(P) == 0 and ends(P, o) == ((0, 0, 0), (4, 4, 3))
            assert all(all(E.vertices(P, a, 2 + b, 4 + c)[1]) for a in (0, 1) for b in (0, 1) for c in (0, 1))


if __name__ == "__main__":
    if "--run" in sys.argv:
        for name in sys.argv[sys.argv.index("--run") + 1:]:
            print(name, len(many(name)), "runs")
        sys.exit()
    for f in (test_long, test_all_small):
        f()
        print("ok  ", f.__name__)
