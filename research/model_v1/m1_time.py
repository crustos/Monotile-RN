"""
m1_time.py -- model_v1, stage S3c: one axis as time (the model of m1_chairs.py).

(a) directions: which permutations of the world axes keep the model and what they do to the three pairings.
(b) reflection positivity.  Reflecting time turns an even site into an odd one, so it needs a map of a chair's own axes
    that is odd and keeps the law; the rule has exactly one, its transposition.  The kernel of a cut link between frame p
    and the image of frame p' must have no negative eigenvalue.
(c) the pairing model: the same model with every block in a pairing state (its 16 chairs share one pairing).  Its state on
    a time slice is one pairing per block of space; the step of time is a product of exact weights of corner 4-cubes.

  python3 research/model_v1/m1_time.py exact       (a), (b), (c) on spaces of 1, 2 and 4 blocks
  python3 research/model_v1/m1_time.py run         Monte Carlo of the pairing model (needs gcc; about 90 minutes)
  python3 research/model_v1/m1_time.py --tests
"""
import itertools
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m1_core as M
import m1_chairs as C

HERE = M.HERE


PLAN = [(4, [0.166, 0.168, 0.170, 0.172, 0.174], 2000, 20000), (6, [0.167, 0.169, 0.171, 0.173], 1500, 6000),
        (8, [0.1675, 0.168, 0.1685, 0.169], 1000, 8000), (10, [0.1675, 0.168, 0.1685], 1000, 4000)]


def compose(a, b):
    return tuple(a[k] for k in b)


def inverse(a):
    return tuple(a.index(k) for k in range(len(a)))


def own_axis_symmetries(N, lw):
    return [t for t in itertools.permutations(range(N))
            if all(lw[nm][t[u], compose(compose(t, s), inverse(t))] == v for nm in lw for (u, s), v in lw[nm].items())]


def kernel(N, lw, name, t, d, x):
    """K[p, p'] over even frames: weight of a link along d between p and the image t p' of p' (x = exp(-beta), or 0 for hard)."""
    ev = C.frames(N, 0)
    return np.array([[1.0 if lw[name][p[d], C.relative(p, compose(t, q))] else x for q in ev] for p in ev])


def direction_symmetry():
    """Even permutations h of the world axes act on positions and frames (p -> p h) and keep the law, which is written in own
    axes.  -> {h: its action on the pairings}; the four that fix every pairing carry any axis to any other."""
    act = {}
    for h in C.frames(4, 0):
        act[h] = tuple(next(C.pairing(compose(p, h)) for p in C.frames(4, 0) if C.pairing(p) == t) for t in range(3))
        assert all(C.pairing(compose(p, h)) == act[h][C.pairing(p)] for p in C.frames(4, 0))
    fix = [h for h in act if act[h] == (0, 1, 2)]
    return act, fix, {(a, h[a]) for h in fix for a in range(4)} == set(itertools.product(range(4), repeat=2))


GRAY = [(0, 0), (0, 1), (1, 1), (1, 0)]


class Corner:
    """Exact weight of the 16 chairs around a corner, given the pairings of their 16 blocks.  Chair a (a in {0,1}^4 is the
    side of the corner it is on) belongs to the block on that side; all 32 links of the 4-cube are across links."""

    def __init__(self, T, beta):
        x = np.exp(-beta)
        self.fr = [[[i for i in range(12) if C.LAB[0][e][i] == t] for t in range(3)] for e in (0, 1)]
        # the chair on side a has coordinate parity 1 - a_d along d, so its frame parity is sum(1 - a_d) = sum(a) mod 2
        self.L = {}
        for d in range(4):
            for e in (0, 1):
                full = np.array(T["ac"][d][e], float)
                full = full + x * (1 - full)
                for s, t in itertools.product(range(3), repeat=2):
                    self.L[d, e, s, t] = full[np.ix_(self.fr[e][s], self.fr[1 - e][t])]
        self.memo = {}

    def link(self, a, b, pa, pb):
        """4 x 4 matrix between sides a and b that differ in one coordinate."""
        d = next(k for k in range(4) if a[k] != b[k])
        if a[d] == 0:
            return self.L[d, sum(a) % 2, pa, pb]
        return self.L[d, sum(b) % 2, pb, pa].T

    def weight(self, conf):
        """conf[a] = pairing of the block on side a"""
        rows = []
        for u in GRAY:
            c = [u + v for v in GRAY]
            m = [self.link(c[k], c[(k + 1) % 4], conf[c[k]], conf[c[(k + 1) % 4]]) for k in range(4)]
            rows.append(np.einsum("ab,bc,cd,da->abcd", *m).reshape(256))
        A = None
        for k in range(4):
            u, v = GRAY[k], GRAY[(k + 1) % 4]
            m = [self.link(u + g, v + g, conf[u + g], conf[v + g]) for g in GRAY]
            R = np.einsum("ae,bf,cg,dh->abcdefgh", *m).reshape(256, 256)
            R = rows[k][:, None] * R
            A = R if A is None else A @ R
        return float(np.trace(A))


def step(corner, shape):
    """The step of time by one block, on a periodic space of shape blocks (axes 0, 1, 2; time is axis 3).
    -> (states, matrix)"""
    cells = list(itertools.product(*[range(n) for n in shape]))
    states = list(itertools.product(range(3), repeat=len(cells)))
    T = np.ones((len(states), len(states)))
    memo = {}
    sides = list(itertools.product((0, 1), repeat=3))
    pos = {c: i for i, c in enumerate(cells)}
    for c in cells:
        ids = [pos[tuple((c[k] + s[k]) % shape[k] for k in range(3))] for s in sides]
        for i, a in enumerate(states):
            la = tuple(a[j] for j in ids)
            for j, b in enumerate(states):
                lb = tuple(b[k] for k in ids)
                key = (la, lb)
                if key not in memo:
                    memo[key] = corner.weight({s + (0,): la[n] for n, s in enumerate(sides)} | {s + (1,): lb[n] for n, s in enumerate(sides)})
                T[i, j] *= memo[key]
    return states, T


def pairing_tables(T):
    """The tables of m1_chairs with the inside contact restricted to equal pairings."""
    lab = C.LAB[0]
    return {"ac": T["ac"], "in": [[[[int(lab[e][i] == lab[1 - e][j]) for j in range(12)] for i in range(12)] for e in (0, 1)] for d in range(4)]}


def series(T, L, beta, therm, sweeps, every, start, seed):
    """-> per measured configuration: D per chair, pairing order"""
    dump = os.path.join(HERE, "cache", f"time_{os.getpid()}.bin")
    C.simulate(4, T, L, [beta], therm, sweeps, seed=seed, every=every, start=start, dump=dump)
    c = np.fromfile(dump, np.uint8).reshape((-1,) + (2 * L,) * 4)
    os.remove(dump)
    idx = np.indices((2 * L,) * 4)
    par = idx.sum(0) % 2
    ac = np.array(T["ac"])
    lab = np.array(C.LAB[0])
    out = []
    for a in c:
        D = 0
        for d in range(4):
            m = idx[d] % 2 == 1
            D += (1 - ac[d][par[m], a[m], np.roll(a, -1, d)[m]]).sum()
        n = np.bincount(lab[par, a].ravel(), minlength=3).max() / a.size
        out.append((D / a.size, (3 * n - 1) / 2))
    return np.array(out)


def run_mc(name, plan, model="pairing"):
    """plan: (L, betas, therm, sweeps).  Each beta from an ordered start and from a disordered one (beta = 0)."""
    T = C.tables(4, C.law(M.Rule(4, 0)))
    T = pairing_tables(T) if model == "pairing" else T
    rng = np.random.default_rng(5)
    res = []
    for L, betas, therm, sweeps in plan:
        for beta in betas:
            for kind in ("ordered", "disordered"):
                st = C.start_state("pairing", L, 7)
                if kind == "disordered":          # turn every block at random: the inside contacts stay satisfied
                    tu, a = C.turns(4), np.array(st).reshape((2 * L,) * 4)
                    for b in itertools.product(range(L), repeat=4):
                        g = int(rng.integers(12))
                        for s in itertools.product((0, 1), repeat=4):
                            x = tuple(2 * b[k] + s[k] for k in range(4))
                            a[x] = tu[g][sum(x) % 2][a[x]]
                    st = a.ravel().tolist()
                r = series(T, L, beta, therm, sweeps, max(1, sweeps // 400), st, 13)
                h, ed = np.histogram(r[:, 1], bins=10, range=(0, 1))
                half = len(r) // 2
                row = dict(model=model, L=L, beta=beta, start=kind, D=round(float(r[:, 0].mean()), 4), D_halves=[round(float(r[:half, 0].mean()), 4), round(float(r[half:, 0].mean()), 4)],
                           D_spread=round(float(r[:, 0].std()), 4), order=round(float(r[:, 1].mean()), 3), order_histogram=h.tolist())
                res.append(row)
                print(json.dumps(row), flush=True)
                json.dump(res, open(os.path.join(HERE, name), "w"), indent=1)
    return res


def run_exact():
    res = {}
    for rule in (M.Rule(3), M.Rule(4, 0)):
        N, lw = rule.N, C.law(rule)
        sy = own_axis_symmetries(N, lw)
        odd = [t for t in sy if M.sign(t) == -1]
        assert len(odd) == 1
        r = dict(own_axis_maps_keeping_the_law=sy, reflection_map=odd[0], through_blocks=[], between_blocks={})
        spectra = [np.linalg.eigvalsh(kernel(N, lw, "in", odd[0], d, 0.0)) for d in range(N)]
        r["through_blocks"] = [round(float(v), 4) + 0.0 for v in spectra[0]]
        r["same_for_every_direction"] = all(np.allclose(spectra[0], s) for s in spectra)
        for beta in (0.05, 0.2, 0.5, 1.0, 2.0):
            r["between_blocks"][str(beta)] = [round(float(v), 4) + 0.0 for v in np.linalg.eigvalsh(kernel(N, lw, "ac", odd[0], 0, np.exp(-beta)))]
        res[rule.name] = r
        print(rule.name, json.dumps(r), flush=True)
    act, fix, trans = direction_symmetry()
    res["axis_permutations_fixing_every_pairing"] = fix
    res["they_carry_any_axis_to_any_other"] = trans
    T4 = C.tables(4, C.law(M.Rule(4, 0)))
    t = own_axis_symmetries(4, C.law(M.Rule(4, 0)))[1]
    ev = C.frames(4, 0)
    Kp = np.array([[float(C.pairing(p) == C.pairing(compose(t, q))) for q in ev] for p in ev])
    res["pairing_model_through_blocks"] = [round(float(v), 4) + 0.0 for v in np.linalg.eigvalsh(Kp)]
    print("axis permutations fixing every pairing:", fix, "carry any axis to any other:", trans)
    print("pairing model, plane through blocks:", res["pairing_model_through_blocks"], flush=True)
    res["step"] = []
    for beta in (0.1, 0.2, 0.5, 1.0, 2.0, 4.0):
        co = Corner(T4, beta)
        # walls: 8 blocks of pairing s against 8 of pairing t, across each direction
        wall = {}
        base = co.weight({a: 0 for a in itertools.product((0, 1), repeat=4)})
        for s, t2 in itertools.permutations(range(3), 2):
            for d in range(4):
                w = co.weight({a: (s if a[d] == 0 else t2) for a in itertools.product((0, 1), repeat=4)})
                wall[f"{s}{t2} direction {d}"] = round(float(-np.log(w / base)), 6)
        row = dict(beta=beta, wall_costs=sorted(set(wall.values())))
        for shape in ((1, 1, 1), (2, 1, 1), (2, 2, 1)):
            st, S = step(co, shape)
            assert np.allclose(S, S.T, rtol=1e-9)
            e = np.sort(np.linalg.eigvalsh(S / S.max()))
            row["x".join(map(str, shape))] = dict(states=len(st), symmetric=True, least_over_largest=float(f"{e[0] / e[-1]:.4g}"),
                                                  negative=int((e < -1e-12 * e[-1]).sum()),
                                                  gap_to_third_excited=round(float(-np.log(abs(e[-4] / e[-1]))), 4) if len(e) > 3 else None,
                                                  splitting_of_three=round(float(-np.log(abs(e[-3] / e[-1]))), 6))
        res["step"].append(row)
        print(json.dumps(row), flush=True)
    json.dump(res, open(os.path.join(HERE, "results_time_exact.json"), "w"), indent=1)


def tests():
    T4 = C.tables(4, C.law(M.Rule(4, 0)))
    g = C.cube_states()
    for beta in (0.3, 1.0):
        co = Corner(T4, beta)
        w = co.weight({a: 1 for a in itertools.product((0, 1), repeat=4)})
        assert abs(w / (2 ** 16 * sum(n * np.exp(-beta * e) for e, n in enumerate(g))) - 1) < 1e-9      # the bit cube, times one idle bit per chair
    # a random corner against a direct Metropolis-free estimate: at beta = 0 every weight is 4^16
    co = Corner(T4, 0.0)
    r = np.random.default_rng(1)
    assert abs(co.weight({a: int(r.integers(3)) for a in itertools.product((0, 1), repeat=4)}) / 4 ** 16 - 1) < 1e-12
    # mixed pairings: the mean weight over uniformly drawn frames, written from the law and not from the class above
    sides = list(itertools.product((0, 1), repeat=4))
    conf = {a: int(r.integers(3)) for a in sides}
    n, D = 400000, 0
    f = {a: r.choice([i for i in range(12) if C.LAB[0][sum(a) % 2][i] == conf[a]], n) for a in sides}
    for a in sides:
        for d in range(4):
            if a[d] == 0:
                b = tuple(1 if k == d else a[k] for k in range(4))
                D = D + 1 - np.array(T4["ac"][d][sum(a) % 2])[f[a], f[b]]
    est = np.exp(-0.3 * D)
    ex = Corner(T4, 0.3).weight(conf) / 4 ** 16
    assert abs(est.mean() / ex - 1) < 5 * est.std() / est.mean() / n ** 0.5, (est.mean(), ex)
    # the restricted sampler at beta = 0: 1/3 of the pairs of blocks are equal, 4 of 16 bad, the others 9 of 16; 2 links per chair
    e = C.simulate(4, pairing_tables(T4), 2, [0.0], 200, 6000, start=C.start_state("pairing", 2, 1))[0]
    assert abs(e[1] - 2 * (4 / 3 + 9 * 2 / 3) / 16) < 5 * e[3] + 1e-3, e
    print("m1_time tests passed: corner weights equal the bit cube and, for mixed pairings, a direct average over frames")

if __name__ == "__main__":
    if "--tests" in sys.argv:
        tests()
    elif "exact" in sys.argv:
        run_exact()
    elif "run" in sys.argv:
        run_mc("results_time_mc.json", PLAN)
