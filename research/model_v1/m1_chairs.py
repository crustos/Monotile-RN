"""
m1_chairs.py -- model_v1, stage S3b: the chair-level model.

One site per chair on a periodic (2L)^N lattice (L blocks a side), F = 3 or 12 frames per site.  A frame is a permutation p:
p[d] is the chair's own axis that lies along world axis d; even at sites of even coordinate sum, odd at the others.  A
contact along d between frames p and q has the relative permutation sigma (sigma(p[k]) = q[k]) and the own axis u = p[d].
Links alternate: inside a block the contact must be in P* (hard), across a face it costs D = 1 if its kind does not occur
inside supertiles.

  python3 research/model_v1/m1_chairs.py law       the contact law; D = 0 states by SAT (needs python-sat)
  python3 research/model_v1/m1_chairs.py states    the two kinds of block state and the exact 4-cube
  python3 research/model_v1/m1_chairs.py phases    Monte Carlo, N = 4, L = 4 and 6 (needs gcc; about 25 minutes)
  python3 research/model_v1/m1_chairs.py change    where pairing order gives way to the checkerboard (about 6 minutes)
  python3 research/model_v1/m1_chairs.py --tests   (needs gcc)

Two kinds of block state (N = 4):
  pairing   the pair of planes {ab | cd} of world axes that carries the chair's own axes {0,1 | 2,3}; 3 values
  axis      the world axis that carries the chair's own axis 2; 4 values
"""
import itertools
import json
import math
import os
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m1_core as M
import m1_block as B

HERE = M.HERE
EXE = os.path.join(HERE, "cache", "chairmc")


def frames(N, parity):
    return [p for p in itertools.permutations(range(N)) if M.sign(p) == (1 if parity == 0 else -1)]


def relative(p, q):
    s = [0] * len(p)
    for k in range(len(p)):
        s[p[k]] = q[k]
    return tuple(s)


def law(rule, level=3):
    """-> {"in": {(u, sigma): allowed}, "ac": {...}}; raises if two contacts disagree."""
    N = rule.N
    opts, touch, inside, across = B.contact_tables(rule, B.occurring(rule, level))
    S = list(itertools.product((1, -1), repeat=N))
    items = [("in", [k for k in range(N) if S[a][k] != S[b][k]][0], a, b, m[0]) for (a, b), m in inside.items()]
    items += [("ac", d, a, b, m[1]) for d in across for (a, b), m in across[d].items()]
    out = {"in": {}, "ac": {}}
    for nm, d, a, b, m in items:
        for i, A in enumerate(opts[a]):
            for j, Q in enumerate(opts[b]):
                p, q = A[0][0], Q[0][0]
                v = bool(m[i, j])
                assert out[nm].setdefault((p[d], relative(p, q)), v) == v, "more than one law"
    return out


def tables(N, lw):
    """T[name][d][parity of the lower site][frame of the lower site][frame of the upper site]"""
    return {nm: [[[[int(lw[nm][p[d], relative(p, q)]) for q in frames(N, 1 - e)] for p in frames(N, e)] for e in (0, 1)]
                 for d in range(N)] for nm in ("in", "ac")}


def sat_state(N, T, L, blocked=None):
    """A state with D = 0 on the (2L)^N torus, or None."""
    from pysat.solvers import Cadical153
    sites = list(itertools.product(range(2 * L), repeat=N))
    idx = {x: i for i, x in enumerate(sites)}
    F = len(frames(N, 0))
    s = Cadical153()
    for x in sites:
        v = idx[x] * F
        s.add_clause([v + i + 1 for i in range(F)])
        for i in range(F):
            for j in range(i):
                s.add_clause([-(v + i + 1), -(v + j + 1)])
        for d in range(N):
            y = tuple((x[k] + (k == d)) % (2 * L) for k in range(N))
            t = T["in" if x[d] % 2 == 0 else "ac"][d][sum(x) % 2]
            w = idx[y] * F
            for i in range(F):
                s.add_clause([-(v + i + 1)] + [w + j + 1 for j in range(F) if t[i][j]])
    if not s.solve():
        return None
    m = {l for l in s.get_model() if l > 0}
    return [next(i for i in range(F) if idx[x] * F + i + 1 in m) for x in sites]


def block_markings(N, T, cap=None):
    """Markings of one block, sites in the order of itertools.product((0, 1))."""
    sites = list(itertools.product((0, 1), repeat=N))
    F = len(frames(N, 0))
    out = []

    def rec(k, cur):
        if cap and len(out) >= cap:
            return
        if k == len(sites):
            out.append(tuple(cur))
            return
        x = sites[k]
        for j in range(F):
            if all(T["in"][d][1 - sum(x) % 2][cur[sites.index(tuple(x[m] - (m == d) for m in range(N)))]][j] for d in range(N) if x[d]):
                rec(k + 1, cur + [j])
    rec(0, [])
    return out


def turns(N):
    """Right multiplication of every frame by an even permutation g of the world axes: it keeps all relative permutations.
    turns[g][parity][frame index]"""
    fr = [frames(N, 0), frames(N, 1)]
    return [[[fr[e].index(tuple(p[g[d]] for d in range(N))) for p in fr[e]] for e in (0, 1)] for g in fr[0]]


def simulate(N, T, L, betas, therm, sweeps, seed=1, every=0, start=None, dump=None):
    """-> list of (beta, D per site, var(D) per site, error of D per site)"""
    src = os.path.join(HERE, "c", "chairmc.c")
    if not os.path.exists(EXE) or os.path.getmtime(EXE) < os.path.getmtime(src):
        os.makedirs(os.path.dirname(EXE), exist_ok=True)
        subprocess.run(["gcc", "-O3", "-march=native", "-o", EXE, src, "-lm"], check=True)
    F = len(frames(N, 0))
    ms = block_markings(N, T) if N == 3 else block_markings(N, T, cap=1)
    if start is None:
        bs = list(itertools.product((0, 1), repeat=N))
        start = [ms[0][bs.index(tuple(c % 2 for c in x))] for x in itertools.product(range(2 * L), repeat=N)]
    flat = lambda t: " ".join(str(v) for d in t for e in d for r in e for v in r)
    fl = ms if N == 3 else []
    inp = "\n".join([f"{N} {F}", flat(T["in"]), flat(T["ac"]), str(len(fl)), " ".join(str(v) for m in fl for v in m),
                     "0" if N == 3 else "12 " + " ".join(str(v) for g in turns(N) for e in g for v in e),
                     f"{L} {seed} {len(betas)} {therm} {sweeps} {every}", " ".join(map(str, betas)), " ".join(map(str, start))])
    r = subprocess.run([EXE] + ([dump] if dump else []), input=inp, capture_output=True, text=True, check=True)
    return [tuple(map(float, l.split())) for l in r.stdout.splitlines()]


def tests():
    T3 = tables(3, law(M.Rule(3)))
    # N = 3, L = 2: all 3^8 states of the 8 blocks, exact mean against the sampler
    ms = block_markings(3, T3)
    assert len(ms) == 3
    bs = list(itertools.product((0, 1), repeat=3))
    pair = np.zeros((3, 3, 3))
    for d in range(3):
        for a, b in itertools.product(range(3), repeat=2):
            for x in bs:
                if x[d] == 1:
                    y = tuple(0 if k == d else x[k] for k in range(3))
                    pair[d, a, b] += 1 - T3["ac"][d][sum(x) % 2][ms[a][bs.index(x)]][ms[b][bs.index(y)]]
    E = np.array([sum(pair[d, t[i], t[bs.index(tuple((x[k] + (k == d)) % 2 for k in range(3)))]] for i, x in enumerate(bs) for d in range(3))
                  for t in itertools.product(range(3), repeat=8)])
    for beta, e, v, err in simulate(3, T3, 2, [0.0, 0.1, 0.4], 200, 40000):
        w = np.exp(-beta * E)
        ex = (w * E).sum() / w.sum()
        assert abs(e - ex / 64) < 5 * err + 1e-3, (beta, e, ex / 64, err)
    T4 = tables(4, law(M.Rule(4, 0)))
    e = simulate(4, T4, 2, [0.0], 200, 8000)[0]
    # at beta = 0 blocks are independent and every frame of a chair is equally likely: 66 of 144 pairs, 2 links per site
    assert abs(e[1] - 2 * 66 / 144) < 5 * e[3] and e[3] < 2e-3, e
    r = run_states()
    assert r["free_iff_pair"] and r["equal_pairing_cost_iff_both_01_planes_contain_d"]
    for kind in ("pairing", "checker", "slab"):
        simulate(4, T4, 2, [1.0], 0, 10, start=start_state(kind, 2, 1))        # the sampler stops if a hard contact is broken
    print("m1_chairs tests passed: N = 3 sampler equals the exact sum over 6561 states; N = 4 at beta = 0 gives", round(e[1], 4), "= 2 * 66/144")


def run_law():
    res, seen = [], []
    for rule in (M.Rule(3), M.Rule(4, 0), M.Rule(4, 1), M.Rule(4, 5)):
        lw = law(rule)
        seen.append(lw)
        r = dict(rule=rule.name, inside_allowed=f"{sum(lw['in'].values())} of {len(lw['in'])}", across_occurring=f"{sum(lw['ac'].values())} of {len(lw['ac'])}")
        for nm in lw:
            r[nm] = {str(u): ["".join(map(str, s)) for (w, s), v in sorted(lw[nm].items()) if w == u and v] for u in range(rule.N)}
        r["inside_independent_of_u"] = len({tuple(x) for x in r["in"].values()}) == 1
        T = tables(rule.N, lw)
        r["D0_state_on_torus_of_L_blocks"] = {str(L): sat_state(rule.N, T, L) is not None for L in (1, 2, 3)}
        res.append(r)
        print(json.dumps(r), flush=True)
    print("the three N = 4 classes have the same law:", seen[1] == seen[2] == seen[3])
    json.dump(res, open(os.path.join(HERE, "results_chairs_law.json"), "w"), indent=1)


PAIRINGS = [{frozenset((0, 1)), frozenset((2, 3))}, {frozenset((0, 2)), frozenset((1, 3))}, {frozenset((0, 3)), frozenset((1, 2))}]


def pairing(p):
    return next(i for i, q in enumerate(PAIRINGS) if frozenset(d for d in range(4) if p[d] in (0, 1)) in q)


def axis(p):
    return p.index(2)


LAB = [[[g(p) for p in frames(4, e)] for e in (0, 1)] for g in (pairing, axis)]


def cube_states():
    """All chairs of the lattice with one pairing: an across link along d costs 1 exactly when d lies in the {0,1} plane of
    both chairs, so each chair is one bit (which plane) and the 16 chairs around a corner decouple from the rest: the
    4-cube C4 x C4, row links cost 1 when both bits are 0, column links when both are 1.  -> [number of states with D = k]"""
    rows = list(itertools.product((0, 1), repeat=4))
    mx = 33
    W = {}
    for a in rows:
        for b in rows:
            W[a, b] = sum((1 - a[k]) * (1 - a[(k + 1) % 4]) for k in range(4)) + sum(x * y for x, y in zip(a, b))
    tot = [0] * mx
    for a0 in rows:
        cur = {a0: {0: 1}}
        for _ in range(4):
            nxt = {}
            for a, pol in cur.items():
                for b in rows:
                    t = nxt.setdefault(b, {})
                    for e, n in pol.items():
                        t[e + W[a, b]] = t.get(e + W[a, b], 0) + n
            cur = nxt
        for e, n in cur[a0].items():
            tot[e] += n
    return tot


def cube_D(g, beta):
    w = [n * math.exp(-beta * e) for e, n in enumerate(g)]
    return sum(e * x for e, x in enumerate(w)) / sum(w) / 16


def run_states():
    T = tables(4, law(M.Rule(4, 0)))
    res = {}
    for nm in ("in", "ac"):
        for A, B_, a, b, ka, kb in (("pairing", "pairing", 0, 0, 3, 3), ("axis", "axis", 1, 1, 4, 4), ("pairing", "axis", 0, 1, 3, 4)):
            for d in range(4):
                res[f"{nm} direction {d}: {A} against {B_}"] = [[sum(T[nm][d][0][i][j] for i in range(12) if LAB[a][0][i] == x
                                                              for j in range(12) if LAB[b][1][j] == y) for y in range(kb)] for x in range(ka)]
    # pairing against axis across a face along d: free exactly when d and the axis are a pair of the pairing
    free = all((res[f"ac direction {d}: pairing against axis"][t][w] == 12) == (frozenset((d, w)) in PAIRINGS[t]) for d in range(4) for t in range(3) for w in range(4))
    same = all((T["ac"][d][0][i][j] == 0) == (p[d] in (0, 1) and q[d] in (0, 1)) for d in range(4) for i, p in enumerate(frames(4, 0))
               for j, q in enumerate(frames(4, 1)) if pairing(p) == pairing(q))
    g = cube_states()
    res.update(free_iff_pair=free, equal_pairing_cost_iff_both_01_planes_contain_d=same, cube_states=g,
               pairing_blocks=3 * 4 ** 16, axis_blocks=4 * 3 ** 16, all_blocks=15610118760, pairing_share=3 * 4 ** 16 / 15610118760)
    assert sum(g) == 2 ** 16
    return res


def observables(cfg, L):
    """-> (pairing order, checkerboard order).  Pairing order (3 m - 1)/2 with m the share of the commonest pairing.
    Checkerboard: b(B) = (largest axis share - largest pairing share) of block B; |mean of (-1)^B b(B)|."""
    a = np.asarray(cfg).reshape((2 * L,) * 4)
    par = np.indices(a.shape).sum(0) % 2
    lab = [np.where(par == 0, np.array(LAB[k][0])[a], np.array(LAB[k][1])[a]) for k in (0, 1)]
    m = np.bincount(lab[0].ravel(), minlength=3).max() / a.size
    sh = []
    for k, n in ((0, 3), (1, 4)):
        c = [(lab[k] == v).reshape(L, 2, L, 2, L, 2, L, 2).sum((1, 3, 5, 7)) for v in range(n)]
        sh.append(np.max(c, 0) / 16)
    sgn = 1 - 2 * (np.indices((L,) * 4).sum(0) % 2)
    return (3 * m - 1) / 2, abs(float((sgn * (sh[1] - sh[0])).mean()))


def start_state(kind, L, seed):
    """Every state here obeys the hard contacts.  'pairing': all blocks pairing 0.  'checker': blocks of even coordinate sum
    a random pairing, odd ones a random axis.  'slab': checker in the first half along axis 0, pairing in the other."""
    r = np.random.default_rng(seed)
    out = np.zeros((2 * L,) * 4, int)
    for b in itertools.product(range(L), repeat=4):
        ch = kind == "checker" or (kind == "slab" and b[0] < L // 2)
        k = 1 if ch and sum(b) % 2 else 0
        v = int(r.integers(4 if k else 3)) if ch else 0
        for s in itertools.product((0, 1), repeat=4):
            x = tuple(2 * b[d] + s[d] for d in range(4))
            e = sum(x) % 2
            out[x] = r.choice([i for i in range(12) if LAB[k][e][i] == v])
    return out.ravel().tolist()


def run_phases(sizes=((4, 1000, 3000), (6, 600, 1200))):
    T = tables(4, law(M.Rule(4, 0)))
    g = cube_states()
    res = []
    dump = os.path.join(HERE, "cache", "phases.bin")
    lo, mid, hi = [0.12, 0.15, 0.17, 0.18, 0.19, 0.2, 0.22], [0.26, 0.29, 0.3, 0.31, 0.32, 0.33, 0.34, 0.36, 0.4], [0.5, 0.75, 1.0, 1.5, 2.0, 3.0]
    for L, therm, sweeps in sizes:
        for kind, betas in (("disordered", lo), ("pairing", lo + mid + hi), ("checker", mid + hi), ("slab", mid)):
            for beta in betas:
                if kind == "disordered":                       # the last configuration at beta = 0
                    simulate(4, T, L, [0.0], 200, 200, seed=3, every=200, start=start_state("checker", L, 3), dump=dump)
                    st = np.fromfile(dump, np.uint8)[-(2 * L) ** 4:].tolist()
                else:
                    st = start_state(kind, L, 5)
                x = simulate(4, T, L, [beta], therm, sweeps, seed=11, every=sweeps // 10, start=st, dump=dump)[0]
                o = np.mean([observables(c, L) for c in np.fromfile(dump, np.uint8).reshape(-1, (2 * L) ** 4)], 0)
                row = dict(L=L, start=kind, beta=beta, D=round(x[1], 4), err=round(x[3], 4), beta2_var=round(beta ** 2 * x[2], 4),
                           pairing_order=round(float(o[0]), 3), checker_order=round(float(o[1]), 3), D_pure_pairing=round(cube_D(g, beta), 4))
                res.append(row)
                print(row, flush=True)
                json.dump(res, open(os.path.join(HERE, "results_chairs_phases.json"), "w"), indent=1)


def run_change(L=4):
    """(1) half checkerboard, half pairing: which one takes the torus.  (2) D on both branches, and the difference of
    ln Z per site, checker minus pairing, integrated from the changeover (d ln Z / d beta = -D)."""
    T = tables(4, law(M.Rule(4, 0)))
    dump = os.path.join(HERE, "cache", "change.bin")
    slab = []
    for beta in (0.4, 0.42, 0.44, 0.46, 0.48, 0.5, 0.55, 0.6, 0.8):
        for seed in (1, 2, 3):
            x = simulate(4, T, L, [beta], 1500, 1000, seed=seed, every=1000, start=start_state("slab", L, seed), dump=dump)[0]
            o = observables(np.fromfile(dump, np.uint8)[-(2 * L) ** 4:], L)
            slab.append(dict(beta=beta, seed=seed, D=round(x[1], 4), pairing_order=round(float(o[0]), 3), checker_order=round(o[1], 3)))
            print(slab[-1], flush=True)
    b = [.5, .55, .6, .65, .7, .75, .8, .9, 1, 1.1, 1.2, 1.35, 1.5, 1.65, 1.8, 2, 2.25, 2.5, 2.75, 3, 3.5, 4, 4.5, 5, 6, 7]
    r = {k: [x[1] for x in simulate(4, T, L, b, 300, 700, seed=9, start=start_state(k, L, 9))] for k in ("pairing", "checker")}
    diff = np.array(r["pairing"]) - np.array(r["checker"])
    steps = (diff[1:] + diff[:-1]) / 2 * np.diff(b)
    out = dict(L=L, slab=slab, beta=b, D_pairing=[round(x, 4) for x in r["pairing"]], D_checker=[round(x, 4) for x in r["checker"]], lnZ_checker_minus_pairing={})
    for b0 in (0.5, 0.55, 0.6, 0.8):
        i = b.index(b0)
        cum = np.concatenate([[0], np.cumsum(steps[i:])])
        out["lnZ_checker_minus_pairing"][f"changeover at {b0}"] = dict(largest=round(float(cum.max()), 4), at_beta_7=round(float(cum[-1]), 4))
    print(out["lnZ_checker_minus_pairing"])
    json.dump(out, open(os.path.join(HERE, "results_chairs_change.json"), "w"), indent=1)


if __name__ == "__main__":
    if "--tests" in sys.argv:
        tests()
    elif "law" in sys.argv:
        run_law()
    elif "states" in sys.argv:
        r = run_states()
        for k, v in r.items():
            print(k, v)
        json.dump(r, open(os.path.join(HERE, "results_chairs_states.json"), "w"), indent=1)
    elif "phases" in sys.argv:
        run_phases()
    elif "change" in sys.argv:
        run_change()
