"""S7: directors on histories of even spaces: closed spaces of cubes with only even edges and a time on them.  See PLAN.md, S7, and c/hist.c.

Every cube stands on a corner.  A space is as in m1_even; ori[a][cube] says which of the two sides of axis a is the later one.
python3 m1_hist.py --tests          (about a minute; compiles c/hist.c)
python3 m1_hist.py --run NAME ...   (NAME in RUNS; writes results_hist.json)"""
import collections
import itertools
import json
import math
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import m1_even as E

EXE = os.path.join(E.CACHE, "hist")
COL = ("V", "hinges", "h2", "k2", "kmax", "D", "mx", "my", "distance", "acc", "T", "largest", "mean_slice")


def build():
    os.makedirs(E.CACHE, exist_ok=True)
    src = os.path.join(E.HERE, "c", "hist.c")
    if not os.path.exists(EXE) or os.path.getmtime(EXE) < os.path.getmtime(src):
        subprocess.run(["gcc", "-O3", "-march=native", "-o", EXE, src, "-lm"], check=True)


def run(sides, gam, J, therm, meas, every, seed, react=1, dump=0, melt=0):
    build()
    a = [EXE, "double", *map(str, sides), "0", *map(str, (gam, J, react, therm, meas, every, seed, 0, dump, melt))]
    out = subprocess.run(a, capture_output=True, text=True)
    if out.returncode:
        raise RuntimeError(out.stdout[-200:])
    return np.array([[float(x) for x in l.split()] for l in out.stdout.splitlines()])


def one(a):
    """a = L, gamma, J, seed, therm, meas, every, melt."""
    L, gam, J, seed, th, me, ev, melt = a
    r = run((L, L, L), gam, J, th, me, ev, seed, 1, 0, melt)
    n, k = 2 * L ** 3, len(r) // 2
    m2 = r[:, 6] ** 2 + r[:, 7] ** 2
    d = {c: r[:, i].mean() for i, c in enumerate(COL) if c not in ("mx", "my")}
    d.update(L=L, n=n, gam=gam, J=J, seed=seed, melt=melt, sweeps=[th, me], m2=m2.mean(), m4=(m2 ** 2).mean(),
             hinges_halves=[r[:k, 1].mean(), r[k:, 1].mean()], distance_halves=[r[:k, 8].mean(), r[k:, 8].mean()], m2_halves=[m2[:k].mean(), m2[k:].mean()])
    return d


RUNS = {
    # space alone: growth of distances and share of hinges, from the flat start and from one mixed at gamma = 0
    "space": [(L, g, 0, s, 4000, 4000, 40, m) for L in (4, 6, 8, 12, 16) for g in (0, .05, .1, .2) for m in ((0,) if g == 0 else (0, 4000)) for s in (1, 2, 3)],
    # directors and space together
    "order": [(L, g, J, s, 4000, 4000, 20, 0) for L in (4, 6, 8, 12, 16) for g in (0, .1) for J in (1.2, 1.4, 1.5, 1.6, 2, 2.5, 4, 6) for s in (1, 2, 3)],
}


def many(name):
    build()
    with ThreadPoolExecutor(os.cpu_count()) as ex:
        out = list(ex.map(one, sorted(RUNS[name], key=lambda a: -a[0])))
    path = os.path.join(E.HERE, "results_hist.json")
    old = json.load(open(path)) if os.path.exists(path) else {}
    old[name] = out
    json.dump(old, open(path, "w"), indent=0)
    return out


# --- an independent version of the rules, for the tests


def unpack(row, n):
    P, t = E.unpack(row[:3 * n + n], n)
    o = [int(x) for x in row[4 * n:]]
    return P, t, tuple(tuple(o[a * n:a * n + n]) for a in range(3))


def components(P, C):
    """The vertices of type C = (x, y, z side): lists of cubes, white w and black h + b."""
    h = len(P[0])
    find, _ = E.vertices(P, *C)
    out = collections.defaultdict(list)
    for w in range(h):
        out[find(w)].append(w)
        out[find(w)].append(h + P[C[0]][w])
    return list(out.values())


def poles(P, o):
    """(first, last) if the causal rule holds at every vertex, else None.  Here by counting pieces: the corners of the link that go up, joined by the
    sides of the link between two of them, must be one piece, and so must those that go down."""
    h = len(P[0])
    first = last = 0
    for b in itertools.product((0, 1), repeat=3):
        C = (b[0], 2 + b[1], 4 + b[2])
        for comp in components(P, C):
            s = set(comp)
            corner, sign, tag = {}, {}, 0                                  # corners of the link are edges of the space: (axis, cycle)
            for a in range(3):
                c, d = (C[i] for i in range(3) if i != a)
                for x in E.cycles(P, c, d):
                    if x[0] in s:
                        tag += 1
                        for w in x:
                            for q in (w, h + P[c][w], h + P[d][w]):
                                corner[q, a] = tag
                                u = o[a][q] != b[a]
                                if sign.setdefault(tag, u) != u:
                                    return None                            # an edge must have one direction
            par = {k: k for k in sign}

            def find(x):
                while par[x] != x:
                    x = par[x]
                return x
            for q in comp:
                for a, e in ((0, 1), (0, 2), (1, 2)):
                    i, j = corner[q, a], corner[q, e]
                    if sign[i] == sign[j]:
                        par[find(i)] = find(j)
            up = len({find(k) for k in sign if sign[k]})
            down = len({find(k) for k in sign if not sign[k]})
            if up > 1 or down > 1:
                return None
            first += down == 0
            last += up == 0
    return first, last


def fold(P, o):
    """The map of the cubes to cells of the flat lattice, from the names and the bits o alone.  Across a side of axis a a cube goes to the next cell if
    that side is the later one for it and the earlier one for its partner (or the reverse), and stays in its cell if both call it the same.
    Returns the cells; fails if two ways around lead to different cells."""
    h = len(P[0])
    inv = [[0] * h for _ in range(6)]
    for c in range(6):
        for w in range(h):
            inv[c][P[c][w]] = w
    cell, todo = {0: (0, 0, 0)}, [0]
    while todo:
        x = todo.pop()
        for c in range(6):
            a, y = c // 2, (h + P[c][x] if x < h else inv[c][x - h])
            assert all(o[e][x] == o[e][y] for e in range(3) if e != a)
            q = list(cell[x])
            if o[a][x] != o[a][y]:
                q[a] += 1 if o[a][x] == c % 2 else -1
            if y not in cell:
                cell[y] = tuple(q)
                todo.append(y)
            assert cell[y] == tuple(q)
    lo = [min(q[a] for q in cell.values()) for a in range(3)]
    return [tuple(cell[x][a] - lo[a] for a in range(3)) for x in range(2 * h)]


def test_fold():
    """The space folds onto the flat lattice without conflict, and the moves never change the cell of a cube; faces of partners lie over one square."""
    for sides, gam in (((4, 4, 3), 0), ((5, 4, 2), 0.1), ((6, 6, 6), 0)):
        n = 2 * math.prod(sides)
        rows = [run(sides, gam, 0, 0, 1, 1, 1, react=2, dump=1)[0]] + list(run(sides, gam, 0, 2000, 90, 30, 3, dump=1))
        cells = []
        for r in rows:
            P, _, o = unpack(r, n)
            cells.append(fold(P, o))
        assert all(c == cells[0] for c in cells)
        assert set(collections.Counter(cells[0]).values()) == {2} and len(set(cells[0])) == math.prod(sides)


def test_exact():
    """All histories from boxes of 2, 8, 12 and 18 cubes that the moves reach (all disc moves of S6, filtered by the independent rule), against the weights."""
    for sides, gam, J in (((2, 1, 1), 0.15, 0.8), ((2, 2, 2), 0.1, 0.0), ((3, 2, 2), 0.05, 0.0), ((3, 3, 2), 0.05, 0.0)):
        n = 2 * math.prod(sides)
        data = [unpack(r, n) for r in run(sides, gam, J, 100, 200000, 2, 5, dump=1)]
        o = data[0][2]
        assert all(d[2] == o for d in data)
        assert poles(data[0][0], o) == (1, 1)
        seen, todo, V0, other = {data[0][0]}, [data[0][0]], E.weights(data[0][0], 0, 0)[0], 0
        while todo:
            P = todo.pop()
            for Q in E.moves(P):
                if Q not in seen and poles(Q, o) == (1, 1):
                    other += E.weights(Q, 0, 0)[0] != V0
                    seen.add(Q)
                    todo.append(Q)
        assert other == 0                                                 # V never changes, though every disc move was tried
        ts = list(itertools.product(range(3), repeat=n)) if J else [None]
        w = {}
        for P in seen:
            s = E.weights(P, 0, gam)[1]
            for t in ts:
                D = 0 if t is None else sum(t[a] == t[n // 2 + P[c][a]] != c // 2 for c in range(6) for a in range(n // 2))
                w[P if t is None else (P, t)] = math.exp(s - J * D)
        Z, N = sum(w.values()), len(data)
        got = collections.Counter(P if t is None or not J else (P, t) for P, t, _ in data)
        assert set(got) <= set(w)
        cl, ex = collections.Counter(), collections.Counter()
        for k, x in w.items():
            cl[round(math.log(x), 9)] += got[k]
            ex[round(math.log(x), 9)] += N * x / Z
        dev = max(abs(cl[k] - ex[k]) / math.sqrt(ex[k]) for k in ex if ex[k] > 200)
        print(f"     {n} cubes: {len(seen)} histories, largest deviation {dev:.1f} sigma")
        assert dev < 5


def test_long():
    """After long runs: the rule holds, one first and one last vertex, the topology is a sphere, V and the slices are those of the start."""
    for gam in (0, 0.1):
        a = run((4, 4, 3), gam, 0, 500, 60, 30, 3)
        assert len(set(a[:, 0])) == len(set(a[:, 10])) == len(set(a[:, 11])) == len(set(a[:, 12])) == 1
        for r in run((4, 4, 3), gam, 0, 500, 60, 30, 3, dump=1):
            P, _, o = unpack(r, 96)
            assert poles(P, o) == (1, 1) and E.betti1(P) == 0


if __name__ == "__main__":
    if "--run" in sys.argv:
        for name in sys.argv[sys.argv.index("--run") + 1:]:
            print(name, len(many(name)), "runs")
        sys.exit()
    for f in (test_fold, test_exact, test_long):
        f()
        print("ok  ", f.__name__)
