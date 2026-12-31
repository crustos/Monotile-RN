"""S6: directors on fluctuating spaces in which every edge joins an even number of cubes.  See PLAN.md, S6, and c/even.c.

A space is n cubes, half white and half black, and six perfect matchings between them, one for each side x0, x1, y0, y1, z0, z1.
python3 m1_even.py --tests          (about 15 seconds; compiles c/even.c)
python3 m1_even.py --run NAME ...   (NAME in RUNS; writes results_even.json; from one to twenty minutes each on two cores)"""
import collections
import itertools
import json
import math
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "cache")
EXE = os.path.join(CACHE, "even")


def build():
    os.makedirs(CACHE, exist_ok=True)
    src = os.path.join(HERE, "c", "even.c")
    if not os.path.exists(EXE) or os.path.getmtime(EXE) < os.path.getmtime(src):
        subprocess.run(["gcc", "-O3", "-march=native", "-o", EXE, src, "-lm"], check=True)


def run(start, sides, lam, gam, J, react, therm, meas, every, seed, *extra):
    build()
    a = [EXE, start, *map(str, sides), *map(str, (lam, gam, J, react, therm, meas, every, seed, *extra))]
    out = subprocess.run(a, capture_output=True, text=True)
    if out.returncode:
        raise RuntimeError(out.stdout[-200:])
    return np.array([[float(x) for x in l.split()] for l in out.stdout.splitlines()])


def one(a):
    """a = start, sides, lambda, gamma, J, seed, therm, meas, every, melt.  Means over one run, and over its two halves."""
    start, sides, lam, gam, J, seed, th, me, ev, melt = a
    r = run(start, sides, lam, gam, J, 1, th, me, ev, seed, 0, 0, melt)
    n, k = math.prod(sides) * (1 if start == "torus" else 2), len(r) // 2
    m2 = r[:, 6] ** 2 + r[:, 7] ** 2
    return {"start": start, "sides": sides, "lam": lam, "gam": gam, "J": J, "seed": seed, "melt": melt, "n": n, "sweeps": [th, me],
            "V": r[:, 0].mean() / n, "V_halves": [r[:k, 0].mean() / n, r[k:, 0].mean() / n], "hinges": r[:, 1].mean(),
            "hinges_halves": [r[:k, 1].mean(), r[k:, 1].mean()], "k2": r[:, 3].mean(), "distance": r[:, 8].mean(),
            "D": r[:, 5].mean(), "m2": m2.mean(), "m4": (m2 ** 2).mean(), "m2_halves": [m2[:k].mean(), m2[k:].mean()]}


def cube(L):
    return (L, L, L)


STARTS = [(m, s) for m in (0, 300) for s in (1, 2)]
RUNS = {
    # directors in the three kinds of space, at the coupling used for the odd slices of S5c
    "phases": [("torus", cube(L), l, g, 2.5, s, 4000, 4000, 20, 0) for l, g in ((0, .1), (1.2, .1), (1, .7)) for L in (6, 8, 12, 16)
               for s in (1, 2, 3, 4)],
    # across the change from crumpled to tree-like, from a flat and from a melted start
    "change": [("torus", cube(L), l, .1, J, s, 12000, 12000, 40, m) for J in (0, 2) for l in (.8, .9, .95, 1.0, 1.05, 1.1, 1.2)
               for L in (6, 8, 12) for m, s in STARTS],
    "ordering": [("torus", cube(L), 0, .1, J, s, 2000, 4000, 10, 0) for J in (0, 1.2, 1.3, 1.4, 1.5, 1.6) for L in (6, 8, 12) for s in (1, 2)],
    "sphere": [("double", sd, 0, .1, J, s, 3000, 4000, 10, 0) for J in (0, 4) for sd in ((8, 8, 4), (16, 4, 4)) for s in (1, 2, 3)],
    "crystal": [("torus", cube(L), l, g, J, s, 20000, 20000, 100, 0) for l, g in ((1, .5), (1, .55), (1.5, .5)) for J in (0, 2)
                for L in (8, 12, 16) for s in (1, 2, 3, 4)],
    "slow": [("torus", cube(L), l, .4, J, s, 8000 if L == 12 else 15000, 8000 if L == 12 else 15000, 50, m) for J in (0, 2)
             for l in (.3, .4, .5, .6, .7) for L in (6, 8, 12) for m, s in STARTS],
    "far": [("torus", cube(L), l, g, 0, s, 30000, 30000, 150, m) for g in (.55, .7, .9) for l in (.4, .8, 1.2, 1.6) for L in (6, 8) for m, s in STARTS],
}


def many(name):
    build()
    with ThreadPoolExecutor(os.cpu_count()) as ex:
        out = list(ex.map(one, RUNS[name]))
    path = os.path.join(HERE, "results_even.json")
    old = json.load(open(path)) if os.path.exists(path) else {}
    old[name] = out
    json.dump(old, open(path, "w"), indent=0)
    return out


def cycles(P, c, d):
    """The edges between sides c and d, as tuples of white cubes.  P[c][white] = black."""
    inv = [0] * len(P[d])
    for w, b in enumerate(P[d]):
        inv[b] = w
    seen, out = set(), []
    for x in range(len(P[c])):
        if x not in seen:
            cyc, w = [], x
            while w not in seen:
                seen.add(w)
                cyc.append(w)
                w = inv[P[c][w]]
            out.append(tuple(cyc))
    return out


PAIRS = [(c, d) for c in range(6) for d in range(c + 1, 6) if c // 2 != d // 2]


def vertices(P, c, d, e):
    """The vertices of type (c, d, e): sets of white cubes; and whether each has Euler number 2."""
    h = len(P[0])
    lab = list(range(h))

    def find(x):
        while lab[x] != x:
            x = lab[x]
        return x
    cy = [x for a, b in ((c, d), (c, e), (d, e)) for x in cycles(P, a, b)]
    for x in cy:
        for w in x:
            lab[find(w)] = find(x[0])
    n = collections.Counter(find(w) for w in range(h))          # white cubes = half the triangles
    f = collections.Counter(find(x[0]) for x in cy)             # corners of the link
    return find, [f[k] - 3 * n[k] + 2 * n[k] == 2 for k in n]


def weights(P, lam, gam):
    V = sum(len(vertices(P, a, 2 + b, 4 + c)[1]) for a in (0, 1) for b in (0, 1) for c in (0, 1))
    return V, lam * V - gam * sum((len(x) - 2) ** 2 for c, d in PAIRS for x in cycles(P, c, d))


def moves(P):
    """Every allowed cut and re-joining (an independent version of move() in c/even.c)."""
    h = len(P[0])
    for c in range(6):
        ax = c // 2
        y, z = 2 * ((ax + 1) % 3), 2 * ((ax + 2) % 3)
        ring = [y, z, y + 1, z + 1]
        for a, b in itertools.combinations(range(h), 2):
            sh = [any(a in x and b in x for x in cycles(P, c, d)) for d in ring]
            m = sum(sh)
            if m in (0, 4) or (m == 2 and sh[0] == sh[2]):
                continue
            bad = False
            for i in range(4):
                if not sh[i] and not sh[(i + 1) % 4]:
                    find, _ = vertices(P, c, ring[i], ring[(i + 1) % 4])
                    bad |= find(a) == find(b)
            if not bad:
                Q = [list(x) for x in P]
                Q[c][a], Q[c][b] = Q[c][b], Q[c][a]
                yield tuple(map(tuple, Q))


def betti1(P):
    """First Betti number over the field of two elements."""
    h = len(P[0])
    n = 2 * h
    faces = {(c, w): c * h + w for c in range(6) for w in range(h)}
    d1 = [(1 << w) ^ (1 << (h + P[c][w])) for (c, w) in faces]                  # dual: a face joins two cubes
    d2 = []
    for c, d in PAIRS:                                                          # an edge is bounded, in the dual, by its faces
        for x in cycles(P, c, d):
            r = 0
            for w in x:
                r ^= (1 << faces[c, w]) ^ (1 << faces[d, w])
            d2.append(r)

    def rank(rows):
        piv = {}
        for r in rows:
            while r:
                k = r.bit_length()
                if k not in piv:
                    piv[k] = r
                    break
                r ^= piv[k]
        return len(piv)
    assert rank(d1) == n - 1
    return len(faces) - rank(d1) - rank(d2)


def unpack(row, n):
    h = n // 2
    r = [int(x) for x in row]
    return tuple(tuple(r[c * h:c * h + h]) for c in range(6)), tuple(r[6 * h:])


def test_exact():
    """All reachable spaces of 4 cubes with their directors, and of 6 cubes, against the weights."""
    for sides, lam, gam, J, react in (((2, 1, 1), 0.3, 0.15, 0.8, 1), ((3, 1, 1), -0.2, 0.1, 0.0, 1)):
        n = 2 * math.prod(sides)
        data = [unpack(r, n) for r in run("double", sides, lam, gam, J, react, 100, 400000, 2, 5, 0, 1)]
        seen, todo = {data[0][0]}, [data[0][0]]
        while todo:
            P = todo.pop()
            for Q in moves(P):
                if Q not in seen:
                    seen.add(Q)
                    todo.append(Q)
        w = {}
        ts = list(itertools.product(range(3), repeat=n)) if J else [None]
        for P in seen:
            V, s = weights(P, lam, gam)
            for t in ts:
                D = 0 if t is None else sum(t[a] == t[n // 2 + P[c][a]] != c // 2 for c in range(6) for a in range(n // 2))
                w[P if t is None else (P, t)] = math.exp(s - J * D)
        Z = sum(w.values())
        got = collections.Counter(P if not J else (P, t) for P, t in data)
        assert set(got) <= set(w)
        N = len(data)
        # group into classes of equal weight: chi^2 over classes
        cl, ex = collections.Counter(), collections.Counter()
        for k, x in w.items():
            cl[round(math.log(x), 9)] += got[k]
            ex[round(math.log(x), 9)] += N * x / Z
        big = [k for k in ex if ex[k] > 200]
        dev = max(abs(cl[k] - ex[k]) / math.sqrt(ex[k]) for k in big)
        print(f"     {n} cubes: {len(seen)} spaces, {len(big)} classes, largest deviation {dev:.1f} sigma")
        assert dev < 5


def test_manifold_and_topology():
    for start, sides, b1 in (("double", (4, 4, 3), 0), ("torus", (4, 4, 4), 3)):
        for lam, gam in ((0, 0), (1.5, 0), (1, 0.1)):
            for r in run(start, sides, lam, gam, 0, 1, 300, 60, 30, 3, 0, 1):
                n = math.prod(sides) * (2 if start == "double" else 1)
                P, _ = unpack(r, n)
                assert all(all(vertices(P, a, 2 + b, 4 + c)[1]) for a in (0, 1) for b in (0, 1) for c in (0, 1))
                assert betti1(P) == b1


def test_flat_torus():
    """react 2 leaves the torus flat.  Order above J_c = 1.444 and none below."""
    m2 = {}
    for J in (1.2, 1.7):
        for L in (6, 12):
            r = run("torus", (L, L, L), 0, 0, J, 2, 2000, 20000, 10, 7)
            m2[J, L] = np.mean(r[:, 6] ** 2 + r[:, 7] ** 2) * L ** 3
    assert m2[1.2, 12] < 2 * m2[1.2, 6] and m2[1.7, 12] > 5 * m2[1.7, 6]


if __name__ == "__main__":
    if "--run" in sys.argv:
        for name in sys.argv[sys.argv.index("--run") + 1:]:
            print(name, len(many(name)), "runs")
        sys.exit()
    for f in (test_exact, test_manifold_and_topology, test_flat_torus):
        f()
        print("ok  ", f.__name__)
