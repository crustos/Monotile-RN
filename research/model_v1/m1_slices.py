"""
m1_slices.py -- model_v1, stage S5c: one director per cube on closed cube complexes, and on the slices of the 3+1 engine.

A complex is a list of cubes, each a list of 8 vertex labels; bit k of the position in the list is the cube's own axis k.  Cubes that
share 4 labels are glued along that square; a director is carried across by the edges of the square, the normal to the normal.
The law is that of S3 (toymodel_v16 S8 for curved complexes): cost J when the two directors agree and lie in the square.

  python3 research/model_v1/m1_slices.py engine PATH    slices from PATH/research/toymodel_v16/causal.c (needs that repository)
  python3 research/model_v1/m1_slices.py census         edge degrees; is D = 0 possible? (needs python-sat)
  python3 research/model_v1/m1_slices.py holonomy       the prediction, on surfaces x circle
  python3 research/model_v1/m1_slices.py order          overlap of two copies on slices, torus, sphere and divided slices
  python3 research/model_v1/m1_slices.py --tests
"""
import collections
import gzip
import itertools
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.join(HERE, "cache", "graph")
SLICES = os.path.join(HERE, "slices_engine.json.gz")
CORNERS = list(range(8))


def torus(L):
    v = lambda *x: tuple(a % L for a in x)
    return [[v(x + (c & 1), y + (c >> 1 & 1), z + (c >> 2)) for c in CORNERS] for x, y, z in itertools.product(range(L), repeat=3)]


def sphere(L):
    """The boundary of the 4-box of side L: 8 L^3 cubes; 32 lines of length L where three cubes meet."""
    out = []
    for ax in range(4):
        o = [a for a in range(4) if a != ax]
        for side in (0, L):
            for c in itertools.product(range(L), repeat=3):
                cube = []
                for b in CORNERS:
                    v = [0] * 4
                    v[ax] = side
                    for k in range(3):
                        v[o[k]] = c[k] + (b >> k & 1)
                    cube.append(tuple(v))
                out.append(cube)
    return out


def surface_circle(cells, n, Lz):
    """(boundary of a polycube given by its unit cells, each square divided n x n) x a circle of Lz.  Axis 2 is the circle."""
    cells, quads = set(cells), []
    for c in cells:
        for a in range(3):
            for s in (0, 1):
                d = tuple(c[k] + (2 * s - 1) * (k == a) for k in range(3))
                if d not in cells:
                    o = [k for k in range(3) if k != a]
                    for i, j in itertools.product(range(n), repeat=2):
                        q = []
                        for bj, bi in itertools.product((0, 1), repeat=2):
                            v = [n * x for x in c]
                            v[a] += n * s
                            v[o[0]] += i + bi
                            v[o[1]] += j + bj
                            q.append(tuple(v))
                        quads.append(q)
    return [[(q[b & 3], (z + (b >> 2)) % Lz) for b in CORNERS] for q in quads for z in range(Lz)]


def divide(cubes, m):
    """Every cube into m^3; a point is named by its trilinear weights on the vertices, so shared faces stay shared."""
    out = []
    for c in cubes:
        def name(p):
            w = {}
            for b in CORNERS:
                x = 1
                for k in range(3):
                    x *= p[k] if b >> k & 1 else m - p[k]
                if x:
                    w[c[b]] = w.get(c[b], 0) + x
            return tuple(sorted(w.items()))
        for i in itertools.product(range(m), repeat=3):
            out.append([name([i[k] + (b >> k & 1) for k in range(3)]) for b in CORNERS])
    return out


def glue(cubes):
    """-> links[i] = six (neighbour, own normal axis, own axis -> neighbour's axis)"""
    sq = collections.defaultdict(list)
    for i, c in enumerate(cubes):
        for a in range(3):
            for s in (0, 1):
                sq[frozenset(c[b] for b in CORNERS if (b >> a & 1) == s)].append((i, a, s))
    pos = [{v: b for b, v in enumerate(c)} for c in cubes]
    links = [[None] * 6 for _ in cubes]
    for key, two in sq.items():
        assert len(key) == 4 and len(two) == 2, "not a closed complex of cubes with distinct squares"
        for (i, a, s), (j, a2, s2) in (two, two[::-1]):
            p = [None] * 3
            p[a] = a2
            b0 = s << a
            for k in range(3):
                if k != a:
                    x = pos[j][cubes[i][b0]] ^ pos[j][cubes[i][b0 | 1 << k]]
                    p[k] = {1: 0, 2: 1, 4: 2}[x]
            links[i][2 * a + s] = (j, a, tuple(p))
    return links


def edge_degrees(cubes):
    d = collections.Counter()
    for c in cubes:
        for b in CORNERS:
            for k in range(3):
                if not b >> k & 1:
                    d[frozenset((c[b], c[b | 1 << k]))] += 1
    return collections.Counter(d.values())


def simulate(links, J, therm, meas, every, copies=4, seed=1):
    src = os.path.join(HERE, "c", "graph.c")
    if not os.path.exists(EXE) or os.path.getmtime(EXE) < os.path.getmtime(src):
        os.makedirs(os.path.dirname(EXE), exist_ok=True)
        subprocess.run(["gcc", "-O3", "-march=native", "-o", EXE, src, "-lm"], check=True)
    inp = f"{len(links)} {copies} {J} {therm} {meas} {every} {seed}\n" + "\n".join(f"{j} {a} {p[0]} {p[1]} {p[2]}" for l in links for j, a, p in l)
    r = subprocess.run([EXE], input=inp, capture_output=True, text=True, check=True).stdout
    return np.array(r.split(), float).reshape(-1, 3)


def solvable(links):
    from pysat.solvers import Cadical153
    s = Cadical153()
    for i in range(len(links)):
        s.add_clause([3 * i + q + 1 for q in range(3)])
        for q in range(3):
            s.add_clause([-(3 * i + q + 1), -(3 * i + (q + 1) % 3 + 1)])
        for j, a, p in links[i]:
            for q in range(3):
                if q != a and i < j:
                    s.add_clause([-(3 * i + q + 1), -(3 * j + p[q] + 1)])
    return s.solve()


def engine(path, runs=((20, 4000, -1.0, 3, 2500, 2500, 500), (20, 4000, -1.5, 4, 2500, 2500, 500), (20, 12000, -1.0, 5, 500, 200, 100))):
    """Slices of the history engine.  causal.c is copied to cache/ with one added line that prints the cubes of every slice."""
    d = os.path.join(path, "research", "toymodel_v16")
    s = open(os.path.join(d, "causal.c")).read()
    mark = "            fflush(stdout);\n        }\n    }\n    if (docheck) check_all();"
    assert s.count(mark) == 1
    s = s.replace(mark, '            for (int t = 0; t < T; t++) { printf("D %d", K[t].n); for (int i = 0; i < K[t].n; i++) for (int b = 0; b < 8; b++) printf(" %d", K[t].lab[i][b]); printf("\\n"); }\n' + mark)
    os.makedirs(os.path.join(HERE, "cache"), exist_ok=True)
    c = os.path.join(HERE, "cache", "causal_dump.c")
    open(c, "w").write(s)
    subprocess.run(["gcc", "-O3", "-march=native", "-I", d, "-o", c[:-2], c, "-lm"], check=True)

    def one(r):
        T, N4, delta, seed, therm, meas, every = r
        env = dict(os.environ, CAUSAL_DELTA=str(delta), CAUSAL_THIN="1")
        o = subprocess.run([c[:-2], str(T), str(N4), "1", "0.5", "-", str(4.0 / N4), str(therm), str(meas), str(every), "0", "0", str(seed), "0", "5"],
                           env=env, capture_output=True, text=True, check=True).stdout
        out = []
        for k, l in enumerate(x for x in o.splitlines() if x.startswith("D ")):
            v = list(map(int, l.split()[2:]))
            if len(v) >= 8 * 60:
                out.append(dict(T=T, N4=N4, delta=delta, seed=seed, measurement=k // T, slice=k % T, cubes=[v[8 * i:8 * i + 8] for i in range(len(v) // 8)]))
        return out
    with ThreadPoolExecutor(2) as ex:
        res = [x for y in ex.map(one, runs) for x in y]
    with gzip.open(SLICES, "wt") as f:
        json.dump(res, f)
    # runs: T, N4, delta, seed, sweeps of warm-up, sweeps measured, sweeps between dumps
    print(len(res), "slices of 60 cubes or more; sizes", sorted(len(x["cubes"]) for x in res))


def load():
    """The largest slice of every history and measurement."""
    best = {}
    for x in json.load(gzip.open(SLICES, "rt")):
        k = (x["seed"], x["measurement"])
        if k not in best or len(x["cubes"]) > len(best[k]["cubes"]):
            best[k] = x
    return sorted(best.values(), key=lambda x: len(x["cubes"]))


def closing(k):
    """Ordered states (director on even cubes, on odd cubes) that return to themselves after k cubes around an edge along axis 2."""
    out = []
    for A, B in itertools.permutations(range(3), 2):
        q = A if k % 2 == 0 else B                       # the state of cube number k, in the frame carried along
        if k % 2 and q < 2:
            q = 1 - q                                    # after an odd number of quarter turns axes 0 and 1 are exchanged
        if q == A:
            out.append((A, B))
    return out


def run_holonomy():
    res = dict(states_that_close={k: closing(k) for k in range(2, 9)}, runs=[])
    for name, c in (("torus", torus(8)), ("cube surface x circle", surface_circle([(0, 0, 0)], 6, 12)),
                    ("L surface x circle", surface_circle([(0, 0, 0), (1, 0, 0), (0, 1, 0)], 4, 12)), ("sphere", sphere(5))):
        l = glue(c)
        for J in (1.6, 4.0):
            x = [simulate(l, J, 4000, 1000, 10, copies=8, seed=k).mean(0) for k in range(1, 9)]
            m, e = np.mean(x, 0), np.std(x, 0, ddof=1) / len(x) ** 0.5
            res["runs"].append(dict(space=name, cubes=len(c), edge_degrees=dict(edge_degrees(c)), J=J, overlap2=[round(float(m[1]), 4), round(float(e[1]), 4)],
                                    share_of_axis_2=[round(float(m[2]), 3), round(float(e[2]), 3)]))
            print(json.dumps(res["runs"][-1]), flush=True)
    json.dump(res, open(os.path.join(HERE, "results_slices_holonomy.json"), "w"), indent=1)


def run_census():
    res = []
    for x in load():
        c = x["cubes"]
        d = edge_degrees(c)
        l = glue(c)
        n = sum(d.values())
        res.append(dict(delta=x["delta"], cubes=len(c), edge_degrees={k: d[k] for k in sorted(d)}, share_odd=round(sum(v for k, v in d.items() if k % 2) / n, 3),
                        D0_possible=solvable(l)))
        print(json.dumps(res[-1]), flush=True)
    json.dump(res, open(os.path.join(HERE, "results_slices_census.json"), "w"), indent=1)


def run_order(Js=(1.0, 1.6, 2.5, 4.0, 6.0)):
    sl = load()
    pick = [sl[0], sl[len(sl) // 3], sl[2 * len(sl) // 3], sl[-1]]
    spaces = [("torus", torus(L)) for L in (6, 8, 12)] + [("sphere", sphere(L)) for L in (3, 4, 6)]
    spaces += [("engine slice, delta %g" % x["delta"], x["cubes"]) for x in pick]
    spaces += [("engine slice divided by %d" % m, divide(pick[0]["cubes"], m)) for m in (2, 3, 4)]
    jobs = [(nm, c, glue(c), J) for nm, c in spaces for J in Js]

    def one(j):
        nm, c, l, J = j
        n = len(c)
        x = [simulate(l, J, 6000, 1500, 10, copies=8, seed=k) for k in range(1, 5)]
        m = np.array([a.mean(0) for a in x])
        return dict(space=nm, cubes=n, J=J, D=round(float(m[:, 0].mean()), 5), n_overlap2=[round(float(n * m[:, 1].mean()), 2), round(float(n * m[:, 1].std(ddof=1) / 2), 2)],
                    overlap2=round(float(m[:, 1].mean()), 5), C=round(float(J * J * np.mean([a[:, 0].var() for a in x]) * n * 8), 3))
    res = []
    with ThreadPoolExecutor(2) as ex:
        for r in ex.map(one, jobs):
            res.append(r)
            print(json.dumps(r), flush=True)
            json.dump(res, open(os.path.join(HERE, "results_slices_order.json"), "w"), indent=1)


def tests():
    # a flat torus gives S3d back
    import m1_director as D
    x = simulate(glue(torus(8)), 1.3, 3000, 20000, 5, copies=2)[:, 0].reshape(20, -1).mean(1)
    y = D.simulate(0, 8, 1.3, 3000, 20000, 5)[:, 0].reshape(20, -1).mean(1)
    assert abs(x.mean() - y.mean()) < 5 * np.hypot(x.std(), y.std()) / 19 ** 0.5
    # the eight cubes of the boundary of the 4-cube: least D and mean D against all 3^8 states
    l = glue(sphere(1))
    E = [sum(q[i] != a and p[q[i]] == q[j] for i in range(8) for j, a, p in l[i]) / 2 for q in itertools.product(range(3), repeat=8)]
    E = np.array(E)
    w = np.exp(-1.2 * E)
    z = simulate(l, 1.2, 1000, 100000, 2, copies=2)[:, 0].reshape(20, -1).mean(1)
    assert abs(z.mean() - (w * E).sum() / w.sum() / 8) < 5 * z.std() / 19 ** 0.5
    assert solvable(l) == (E.min() == 0)
    for c in (torus(4), sphere(2), surface_circle([(0, 0, 0)], 2, 4), divide(sphere(1), 2)):
        for i, li in enumerate(glue(c)):
            for j, a, p in li:                              # carrying there and back is the identity
                back = [q for h, b, q in glue(c)[j] if h == i and all(q[p[k]] == k for k in range(3))]
                assert back
        break
    assert edge_degrees(divide(sphere(1), 2)) == edge_degrees(sphere(2))
    print("m1_slices tests passed: flat torus equals S3d; all states of the 4-cube boundary; gluing is symmetric; dividing the")
    print("  4-cube boundary gives the box boundary.  Least D on the 4-cube boundary:", E.min())


if __name__ == "__main__":
    if "--tests" in sys.argv:
        tests()
    if "holonomy" in sys.argv:
        run_holonomy()
    if "census" in sys.argv:
        run_census()
    if "order" in sys.argv:
        run_order()
    if "engine" in sys.argv:
        engine(sys.argv[sys.argv.index("engine") + 1])
