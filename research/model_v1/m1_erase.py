"""
m1_erase.py -- model_v1, stage S1 (D8): erase the marks of a ball; how many re-markings does the outside allow?

The ball of radius r about an interior tile is the set of tiles within r contacts of it.  The cells of all tiles are kept.
Every tile of the ball may take any of its frames with the same cells (3 for N = 3, 12 for N = 4); tiles outside keep
theirs.  Counted: the re-markings of the ball with every contact good, among the ball's tiles and with the outside.
Only balls all of whose tiles are interior are used, so that every contact of the ball is inside the patch.

  python3 research/model_v1/m1_erase.py            runs N = 3 (level 4, r = 1..4) and N = 4 class 0 (level 3, r = 1, 2;
                                                   level 4, r = 1..3 with --deep, several minutes); writes results_erase.json
  python3 research/model_v1/m1_erase.py --tests

Also counted: the markings of a whole level-n patch with every contact good when one tile is given each of its frames and
all other marks are erased (seeded); and, for N = 3, when all marks are erased and when only the interior ones are (whole).

Method: (1) each erased tile loses the frames that are bad with a fixed neighbour; (2) arc consistency among erased tiles,
to a fixed point; (3) what is left is counted exactly by a search with forward checking (cap 10^6).
'rounds' is the number of sweeps of (2) before nothing changes; 'by_propagation' says that (1) and (2) alone leave one
frame for every tile.
"""
import json
import os
import random
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m1_core as M

HERE = M.HERE


def erase(patch, ball, cap=10 ** 6):
    """-> dict(count, by_propagation, rounds, after_outside): the admissible re-markings of the erased set."""
    rule = patch.rule
    ball = sorted(ball)
    inball = set(ball)
    opts = {i: rule.remarks(patch.tiles[i]) for i in ball}
    dom = {}
    for i in ball:                                                   # (1) against the fixed outside
        out = [j for j in patch.nb[i] if j not in inball]
        dom[i] = [a for a, A in enumerate(opts[i]) if all(rule.good(A, patch.tiles[j]) for j in out)]
    after_outside = [len(dom[i]) for i in ball]
    inner = {i: [j for j in patch.nb[i] if j in inball] for i in ball}
    memo = {}

    def ok(i, a, j, b):
        key = (i, a, j, b) if i < j else (j, b, i, a)
        v = memo.get(key)
        if v is None:
            v = memo[key] = rule.good(opts[i][a], opts[j][b])
        return v

    rounds, changed = 0, True
    while changed:                                                   # (2) arc consistency
        changed = False
        for i in ball:
            keep = [a for a in dom[i] if all(any(ok(i, a, j, b) for b in dom[j]) for j in inner[i])]
            if len(keep) != len(dom[i]):
                dom[i] = keep
                changed = True
        rounds += changed
        if any(not dom[i] for i in ball):
            return dict(count=0, by_propagation=False, rounds=rounds, after_outside=after_outside)
    if all(len(dom[i]) == 1 for i in ball):
        good = all(ok(i, dom[i][0], j, dom[j][0]) for i in ball for j in inner[i] if j > i)
        return dict(count=int(good), by_propagation=True, rounds=rounds, after_outside=after_outside)
    order, seen = [], set()                                          # (3) exact count; each tile after a neighbour of it
    for start in sorted(ball, key=lambda i: len(dom[i])):
        if start in seen:
            continue
        seen.add(start)
        queue = [start]
        while queue:
            i = queue.pop(0)
            order.append(i)
            for j in sorted(inner[i], key=lambda x: len(dom[x])):
                if j not in seen:
                    seen.add(j)
                    queue.append(j)
    sys.setrecursionlimit(max(sys.getrecursionlimit(), len(order) + 1000))
    count = [0]
    assign = {}

    def bt(k):
        if count[0] >= cap:
            return
        if k == len(order):
            count[0] += 1
            return
        i = order[k]
        for a in dom[i]:
            if all(ok(i, a, j, assign[j]) for j in inner[i] if j in assign):
                assign[i] = a
                bt(k + 1)
                del assign[i]

    bt(0)
    return dict(count=count[0], by_propagation=False, rounds=rounds, after_outside=after_outside)


def whole(rule, level):
    """All marks of the level-n patch erased, and all marks of its interior tiles erased with the others kept."""
    patch = M.Patch.level(rule, level)
    e = erase(patch, set(range(len(patch.tiles))))
    inter = {i for i in range(len(patch.tiles)) if patch.interior[i]}
    e2 = erase(patch, inter) if inter else None
    return dict(rule=rule.name, level=level, tiles=len(patch.tiles), all_erased=e["count"], interior=len(inter),
                interior_erased=(e2["count"] if e2 else None), interior_by_propagation=(e2["by_propagation"] if e2 else None))


def seeded(rule, level, seed=0):
    """Give tile `seed` each of its frames in turn, erase all other marks, and count the markings of the patch.
    -> (counts for each frame, whether propagation alone decided each)."""
    patch = M.Patch.level(rule, level)
    counts, prop = [], []
    for A in rule.remarks(patch.tiles[seed]):
        tiles = list(patch.tiles)
        tiles[seed] = A
        e = erase(M.Patch(rule, tiles), set(range(len(tiles))) - {seed}, cap=1000)
        counts.append(e["count"])
        prop.append(e["by_propagation"])
    return counts, prop


def run_rule(rule, level, radii, samples=200, seed=1):
    t0 = time.time()
    patch = M.Patch.level(rule, level)
    depth = patch.depth()
    rng = random.Random(seed)
    out = dict(rule=rule.name, level=level, tiles=len(patch.tiles), interior=sum(patch.interior), max_depth=max(depth), radii={})
    for r in radii:
        centres = [i for i in range(len(patch.tiles)) if depth[i] > r]
        if not centres:
            out["radii"][r] = dict(centres=0)
            continue
        pick = centres if len(centres) <= samples else rng.sample(centres, samples)
        res = [(len(patch.ball(i, r)), erase(patch, patch.ball(i, r))) for i in pick]
        sizes = [n for n, _ in res]
        counts = {}
        for _, e in res:
            counts[e["count"]] = counts.get(e["count"], 0) + 1
        out["radii"][r] = dict(centres=len(centres), used=len(pick), ball_tiles=[min(sizes), max(sizes)],
                               counts={str(k): v for k, v in sorted(counts.items())},
                               by_propagation=sum(e["by_propagation"] for _, e in res),
                               max_rounds=max(e["rounds"] for _, e in res),
                               fixed_by_outside_alone=sum(all(x == 1 for x in e["after_outside"]) for _, e in res),
                               mean_frames_left_by_outside=round(sum(sum(e["after_outside"]) for _, e in res) / sum(sizes), 3))
        print(f"  {rule.name} level {level} r = {r}: {out['radii'][r]}", flush=True)
    out["seconds"] = round(time.time() - t0)
    return out


def tests():
    r3 = M.Rule(3)
    p = M.Patch.level(r3, 3)
    d = p.depth()
    i = max(range(len(p.tiles)), key=lambda x: d[x])
    assert d[i] >= 2
    e = erase(p, p.ball(i, 0))                     # one tile: first_facts' statement
    assert e["count"] == 1 and e["by_propagation"]
    e = erase(p, p.ball(i, 1))
    assert e["count"] >= 1                          # the certified marking is always one of them
    # an erased set with no constraint from outside is counted by brute force and compared
    import itertools
    ball = sorted(p.ball(i, 1))
    opts = {t: r3.remarks(p.tiles[t]) for t in ball}
    brute = 0
    for ch in itertools.product(range(3), repeat=len(ball)):
        over = {t: opts[t][a] for t, a in zip(ball, ch)}
        if all(not p.bad(t, over[t], over) for t in ball):
            brute += 1
    assert brute == e["count"], (brute, e)
    assert seeded(r3, 2) == ([1, 1, 1], [True, True, True])
    assert seeded(M.Rule(4, 0), 1) == ([1] * 12, [True] * 12)
    print("m1_erase tests passed: one erased tile has 1 re-marking; a ball of radius 1 (%d tiles) has %d, as by brute force" % (len(ball), brute))


if __name__ == "__main__":
    if "--tests" in sys.argv:
        tests()
        sys.exit(0)
    res = [run_rule(M.Rule(3), 4, (1, 2, 3, 4)), run_rule(M.Rule(4, 0), 3, (1, 2))]
    for rule, levels in ((M.Rule(3), (2, 3, 4)), (M.Rule(4, 0), (1, 2, 3))):
        for n in levels:
            counts, prop = seeded(rule, n)
            w = dict(rule=rule.name, level=n, tiles=(2 ** rule.N) ** n, markings_for_each_frame_of_one_tile=counts,
                     markings=sum(counts), by_propagation_alone=all(prop))
            print("  whole patch, one tile's frame given:", w, flush=True)
            res.append(w)
    for n in (2, 3, 4):
        w = whole(M.Rule(3), n)
        print("  whole patch:", w, flush=True)
        res.append(w)
    if "--deep" in sys.argv:
        res.append(run_rule(M.Rule(4, 0), 4, (1, 2, 3), samples=60))
    json.dump(res, open(os.path.join(HERE, "results_erase.json"), "w"), indent=1)
