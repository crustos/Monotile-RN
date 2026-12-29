"""
m1_price.py -- model_v1, stage S2 (D6): what a wrong mark costs.

(a) one interior tile given each of its other frames: the number of its contacts that go bad.
(b) two touching interior tiles re-marked together: is any joint change cheaper than the cheaper of the two single ones?
(d) N = 3: the tiles on the diagonal of a supertile as a chain with three states each (chain()).
(c) a whole level-m supertile turned by a rotation of its own cells.  The cells of a supertile are a chair of side 2^m and
    are mapped to themselves by every permutation of the supertile's own axes; the even ones are rotations (2 besides the
    identity for N = 3, 11 for N = 4).  Turning the supertile re-marks all its tiles and keeps every cell.  Contacts inside
    stay good (a rotated good patch); the contacts across its surface are what is counted, against their number and by
    the direction of the facet.

  python3 research/model_v1/m1_price.py            N = 3 (level 5) and N = 4 class 0 (level 3); writes results_price.json
  python3 research/model_v1/m1_price.py --deep     adds N = 4 class 0 at level 4 (supertiles of 16 and 256 tiles)
  python3 research/model_v1/m1_price.py --tests
"""
import itertools
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m1_core as M
from chairN import apply, compose, inverse, vadd, vsub

HERE = M.HERE


def child_index(rule, i):
    """Which child of its level-1 supertile tile i of a level patch is (the order of Chair.children)."""
    return i % (2 ** rule.N)


def singles(patch):
    rule = patch.rule
    out = {}
    cost = {}
    for i in range(len(patch.tiles)):
        if not patch.interior[i]:
            continue
        cs = []
        for A in rule.remarks(patch.tiles[i]):
            if A == patch.tiles[i]:
                continue
            cs.append(len(patch.bad(i, A)))
        cost[i] = cs
        key = (child_index(rule, i), len(patch.nb[i]))
        out.setdefault(key, []).append(tuple(sorted(cs)))
    return cost, out


def pairs(patch, cost, limit=400):
    rule = patch.rule
    res = dict(pairs=0, cheaper_than_cheapest_single=0, cheaper_than_sum=0, least=None, examples=[])
    done = 0
    for i in sorted(cost):
        for j in patch.nb[i]:
            if j <= i or j not in cost:
                continue
            best = None
            for A in rule.remarks(patch.tiles[i]):
                if A == patch.tiles[i]:
                    continue
                for B in rule.remarks(patch.tiles[j]):
                    if B == patch.tiles[j]:
                        continue
                    h = patch.H({i: A, j: B})
                    best = h if best is None or h < best else best
            res["pairs"] += 1
            res["least"] = best if res["least"] is None or best < res["least"] else res["least"]
            if best < min(min(cost[i]), min(cost[j])):
                res["cheaper_than_cheapest_single"] += 1
            if best < min(cost[i]) + min(cost[j]):
                res["cheaper_than_sum"] += 1
            done += 1
            if done >= limit:
                return res
    return res


def additive(patch, n, samples=600, seed=2):
    """Touching interior pairs: is the price of every joint re-marking the sum of the two single prices?
    For N = 3 the pairs are split by whether the two tiles lie on the same diagonal (same digits up to the trailing 0s
    and 1s of their indices)."""
    import random
    rule = patch.rule
    base = 2 ** rule.N

    def line(i):
        d = []
        for _ in range(n):
            d.append(i % base)
            i //= base
        d.reverse()
        while d and d[-1] in (0, 1):
            d.pop()
        return tuple(d)

    inter = [i for i in range(len(patch.tiles)) if patch.interior[i]]
    out = {}
    for i in random.Random(seed).sample(inter, min(samples, len(inter))):
        hi = {A: patch.H({i: A}) for A in rule.remarks(patch.tiles[i])}
        for j in patch.nb[i]:
            if j <= i or not patch.interior[j]:
                continue
            hj = {B: patch.H({j: B}) for B in rule.remarks(patch.tiles[j])}
            add = all(patch.H({i: A, j: B}) == hi[A] + hj[B] for A in hi for B in hj)
            key = ("prices add" if add else "prices do not add")
            if rule.N == 3:
                key = ("same diagonal, " if line(i) == line(j) else "different diagonals, ") + key
            out[key] = out.get(key, 0) + 1
    return dict(sorted(out.items()))


def supertiles(rule, n, m):
    """The level-m supertiles of the level-n patch: (pose, first tile index); their tiles are consecutive in Chair.patch."""
    level = [(rule.ch.id, tuple([0] * rule.N))]
    for lev in range(n, m, -1):
        nxt = []
        for G, T in level:
            nxt += rule.ch.sub_children(G, T, lev)
        level = nxt
    size = (2 ** rule.N) ** m
    return [(S, k * size) for k, S in enumerate(level)], size


def turned(patch, S, first, size, q):
    """The tiles of the supertile with pose S turned by the permutation q of its own axes.  -> {tile index: new pose}."""
    rule = patch.rule
    G, T = S
    rot = compose(compose(G, q), inverse(G))
    cellmap = {patch.cells[i]: i for i in range(first, first + size)}
    over = {}
    for i in range(first, first + size):
        g, t = patch.tiles[i]
        new = (compose(rot, g), vadd(apply(rot, vsub(t, T)), T))
        j = cellmap.get(rule.cubes(new))
        assert j is not None, "the turned supertile does not have the same cells"
        over[j] = new
    assert len(over) == size
    return over


def order(rule, q):
    k, x = 1, q
    while x != rule.ch.id:
        x, k = compose(x, q), k + 1
    return k


def walls(patch, n, ms, most=30):
    """Turn level-m supertiles that lie inside the patch by each rotation of their own cells."""
    rule = patch.rule
    out = []
    for m in ms:
        sups, size = supertiles(rule, n, m)
        inside = [(S, f) for S, f in sups if all(patch.interior[i] for i in range(f, f + size))]
        rows = {}
        surf = set()
        for S, first in inside[:most]:
            members = set(range(first, first + size))
            surface = [(i, j) for i in members for j in patch.nb[i] if j not in members]
            surf.add(len(surface))
            for q in rule.even:
                if q == rule.ch.id:
                    continue
                over = turned(patch, S, first, size, q)
                bad_in = sum(1 for i in members for j in patch.nb[i] if j in members and j > i and not rule.good(over[i], over[j]))
                bad = sum(1 for i, j in surface if not rule.good(over[i], patch.tiles[j]))
                moved = sum(1 for i in members if over[i] != patch.tiles[i])
                key = f"rotation of order {order(rule, q)}, {moved} tiles changed, {bad} bad on the surface, {bad_in} bad inside"
                rows[key] = rows.get(key, 0) + 1
        out.append(dict(m=m, tiles=size, supertiles_inside=len(inside), turned=min(most, len(inside)),
                        surface_contacts=sorted(surf), cases=dict(sorted(rows.items()))))
    return out


def chain(patch, n, m, most=30):
    """N = 3.  The 2^m tiles of a level-m supertile on its diagonal (children 0 and 1 at every level) are the only ones
    a rotation of the supertile changes.  Give each of them its own turn t in {0, 1, 2} (the pose it has when the
    supertile is turned t times) and compare H with
        (number of neighbours on the diagonal with different t) + a [t != 0 at the first end] + b [t != 0 at the last end],
    the first end being the tile that is child 0 at every level and the last the one that is child 1 at every level.
    -> {(a, b): number of supertiles}; raises if the formula fails for some supertile and every a, b in {1, 3}."""
    rule = patch.rule
    assert rule.N == 3
    sups, size = supertiles(rule, n, m)
    inside = [(S, f) for S, f in sups if all(patch.interior[i] for i in range(f, f + size))]
    q = [x for x in rule.even if x != rule.ch.id][0]
    found = {}
    for S, first in inside[:most]:
        G, T = S
        axis = []
        for ds in itertools.product((0, 1), repeat=m):
            k = 0
            for d in ds:
                k = k * 8 + d
            axis.append(first + k)
        rots = [rule.ch.id, compose(compose(G, q), inverse(G))]
        rots.append(compose(rots[1], rots[1]))
        cen = {i: [sum(c[k] for c in patch.cells[i]) / len(patch.cells[i]) for k in range(3)] for i in axis}
        axis.sort(key=lambda i: sum((a - b) ** 2 for a, b in zip(cen[i], cen[first])))     # from the all-0 tile
        assert axis[0] == first and axis[-1] == first + (size - 1) // 7                    # ... to the all-1 tile
        poses = {}
        for i in axis:
            g, t = patch.tiles[i]
            poses[i] = [(compose(R, g), vadd(apply(R, vsub(t, T)), T)) for R in rots]
            assert all(rule.cubes(x) == patch.cells[i] for x in poses[i])
        L = len(axis)
        if L <= 8:
            states = itertools.product(range(3), repeat=L)
        else:
            states = [tuple(1 + (c % 2) if a <= k < b else 0 for k in range(L)) for a in range(L) for b in range(a + 1, L + 1) for c in (0, 1)]
        ok = {(a, b): True for a in (1, 3) for b in (1, 3)}
        for ts in states:
            over = {i: poses[i][t] for i, t in zip(axis, ts) if t}
            h = patch.H(over) if over else 0
            base = sum(1 for k in range(L - 1) if ts[k] != ts[k + 1])
            for a, b in ok:
                ok[a, b] = ok[a, b] and h == base + a * (ts[0] != 0) + b * (ts[-1] != 0)
        a = [x for x in ok if ok[x]]
        assert len(a) == 1, "the chain formula fails"
        found[a[0]] = found.get(a[0], 0) + 1
    return found


def run(rule, n, ms):
    t0 = time.time()
    patch = M.Patch.level(rule, n)
    assert patch.H() == 0
    cost, bykey = singles(patch)
    allc = [c for cs in cost.values() for c in cs]
    hist = {}
    for c in allc:
        hist[c] = hist.get(c, 0) + 1
    least = {}
    for i, cs in cost.items():
        least[min(cs)] = least.get(min(cs), 0) + 1
    res = dict(rule=rule.name, level=n, interior=len(cost),
               single=dict(cost_histogram={str(k): v for k, v in sorted(hist.items())},
                           least_cost_per_tile={str(k): v for k, v in sorted(least.items())},
                           share_of_contacts_bad=[round(min(c / len(patch.nb[i]) for i, cs in cost.items() for c in cs), 3),
                                                  round(max(c / len(patch.nb[i]) for i, cs in cost.items() for c in cs), 3)],
                           by_child_and_degree={f"child {k[0]}, {k[1]} neighbours": sorted({min(x) for x in v}) for k, v in sorted(bykey.items())}))
    print(f"{rule.name} level {n}: single re-markings {res['single']['cost_histogram']}; least per tile {res['single']['least_cost_per_tile']}", flush=True)
    res["pairs"] = pairs(patch, cost)
    print("  pairs:", res["pairs"], flush=True)
    res["pairs_additive"] = additive(patch, n, samples=600 if rule.N == 3 else 150)
    print("  touching pairs, all joint re-markings:", res["pairs_additive"], flush=True)
    res["walls"] = walls(patch, n, ms)
    for w in res["walls"]:
        print(f"  turned level-{w['m']} supertile ({w['tiles']} tiles, {w['turned']} of {w['supertiles_inside']} inside, surface contacts {w['surface_contacts']}):", flush=True)
        for k, v in w["cases"].items():
            print(f"      {k}: {v}", flush=True)
    whole, size = supertiles(rule, n, n)
    marks = {tuple(sorted(patch.tiles))}
    for q in rule.even:
        over = turned(patch, whole[0][0], 0, size, q)
        assert patch.H(over) == 0
        marks.add(tuple(sorted(over.values())))
    res["whole_patch_turned"] = dict(rotations=len(rule.even), all_good=True, distinct_markings=len(marks))
    print("  the whole patch turned by each rotation of its own cells:", res["whole_patch_turned"], flush=True)
    if rule.N == 3:
        res["chain"] = [dict(m=m, end_prices={f"{k[0]} and {k[1]}": v for k, v in chain(patch, n, m).items()}) for m in ms]
        print("  chain formula holds; prices of the two ends -> supertiles:", res["chain"], flush=True)
    res["seconds"] = round(time.time() - t0)
    return res


def tests():
    r3 = M.Rule(3)
    p = M.Patch.level(r3, 3)
    cost, _ = singles(p)
    assert len(cost) == 225 and all(min(cs) >= 1 for cs in cost.values())      # first_facts: no free single change
    i = next(iter(cost))
    A = [x for x in r3.remarks(p.tiles[i]) if x != p.tiles[i]][0]
    assert p.H({i: A}) == len(p.bad(i, A))
    sups, size = supertiles(r3, 3, 1)
    assert size == 8 and len(sups) == 64 and all(p.tiles[f] == r3.ch.sub_children(S[0], S[1], 1)[0] for S, f in sups)
    # turning the whole patch by its own three-fold rotation gives a marking with H = 0 that differs from the original
    whole, size = supertiles(r3, 3, 3)
    q = [x for x in r3.even if x != r3.ch.id][0]
    over = turned(p, whole[0][0], 0, 512, q)
    assert p.H(over) == 0 and sum(1 for i in over if over[i] != p.tiles[i]) > 0
    assert sum(chain(p, 3, 1, most=8).values()) == 8
    print("m1_price tests passed: every single re-marking costs at least one contact; the whole patch turned by its own")
    print("  three-fold rotation is another marking with H = 0")


if __name__ == "__main__":
    if "--tests" in sys.argv:
        tests()
        sys.exit(0)
    out = os.path.join(HERE, "results_price.json")
    deep = lambda r: r["rule"] == "N4_class0" and r["level"] == 4
    if "--deep" in sys.argv:                       # N = 4, level 4: 65536 tiles, about six minutes
        new = [run(M.Rule(4, 0), 4, (1, 2))]
        res = [r for r in json.load(open(out)) if not deep(r)] + new
    else:
        new = [run(M.Rule(3), 5, (1, 2, 3)), run(M.Rule(4, 0), 3, (1,))]
        res = new + ([r for r in json.load(open(out)) if deep(r)] if os.path.exists(out) else [])
    json.dump(res, open(out, "w"), indent=1)
