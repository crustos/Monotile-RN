"""
m1_block.py -- model_v1, stage S3 (D1): the block, and the law across its faces.

The block is {0..3}^N minus its 2^N corner cells: 2^N chairs around the centre, one per orthant, each with 3 (N = 3) or
12 (N = 4) frames.  Blocks are put on the lattice 4 Z^N; the corner cells stay open.

Two sets of relative poses are used, and the difference between them is the result of this stage:

  P*         the closure of the paper (cert6.closure).  H counts contacts outside it.
  occurring  the relative poses of touching tiles inside a level-n supertile (the same set for every n from 2 or 3 on).
             It is a proper subset of P*.  D counts contacts that are in P* and not in it.

  python3 research/model_v1/m1_block.py            writes results_block.json (about a minute)
  python3 research/model_v1/m1_block.py --tests
"""
import itertools
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m1_core as M
from chairN import apply, compose, det, vadd, vsub

HERE = M.HERE


def occurring(rule, n):
    """The relative poses (both orders) of touching tiles in the level-n patch."""
    p = M.Patch.level(rule, n)
    return {rule.ch.rel(p.tiles[i], p.tiles[j]) for i in range(len(p.tiles)) for j in p.nb[i]}


def contact_tables(rule, occ):
    """For every pair of touching chairs of one block, and every pair of facing chairs of two blocks across each axis:
    the matrices over the two frames of (in P*) and (occurring).
    -> inside {(a, b): (mP, mO)}, across {d: {(a, b): (mP, mO)}} with a in the block at 0 and b in the block at 4 e_d."""
    opts, touch = M.block(rule)
    n, N = len(opts), rule.N

    def tab(a, b, sh):
        Bs = [(B[0], vadd(B[1], sh)) for B in opts[b]]
        mP = np.array([[rule.good(A, B) for B in Bs] for A in opts[a]], dtype=bool)
        mO = np.array([[rule.ch.rel(A, B) in occ for B in Bs] for A in opts[a]], dtype=bool)
        return mP, mO

    zero = tuple([0] * N)
    inside = {(a, b): tab(a, b, zero) for a in range(n) for b in touch[a]}
    across = {}
    for d in range(N):
        sh = tuple(4 if k == d else 0 for k in range(N))
        P = M.Patch(rule, [o[0] for o in opts] + [(o[0][0], vadd(o[0][1], sh)) for o in opts])
        across[d] = {(i, j - n): tab(i, j - n, sh) for i in range(n) for j in P.nb[i] if j >= n}
    return opts, touch, inside, across


def fillings3(opts, touch, inside):
    n = len(opts)
    return [js for js in itertools.product(range(len(opts[0])), repeat=n)
            if all(inside[a, b][0][js[a], js[b]] for a in range(n) for b in touch[a] if b > a)]


def directors(rule, opts, fills):
    """N = 3.  The rotations of the block about its centre permute the fillings.  -> for each filling the axis of the
    quarter turns that fix it, and the number of rotations that fix it."""
    N = rule.N
    c = tuple([2] * N)
    rots = [(p, s) for p in itertools.permutations(range(N)) for s in itertools.product((1, -1), repeat=N) if det((p, s)) == 1]
    index = {pose: (a, j) for a, o in enumerate(opts) for j, pose in enumerate(o)}
    out = []
    for f in fills:
        fixed, axes = 0, set()
        for g in rots:
            img = [None] * len(opts)
            for a, j in enumerate(f):
                h, t = opts[a][j]
                b, k = index[(compose(g, h), vadd(apply(g, vsub(t, c)), c))]
                img[b] = k
            if tuple(img) == f:
                fixed += 1
                p, s = g
                fix = [k for k in range(N) if p[k] == k and s[k] == 1]
                if len(fix) == 1 and sorted(p) != list(p):          # a quarter turn about axis fix[0]
                    axes.add(fix[0])
        assert len(axes) == 1
        out.append((axes.pop(), fixed))
    return out


def face_law3(fills, across):
    """N = 3.  H and D across each axis for each pair of fillings.  -> {d: (H table, D table)}"""
    out = {}
    for d, tabs in across.items():
        Ht = [[sum(int(not mP[x[a], y[b]]) for (a, b), (mP, mO) in tabs.items()) for y in fills] for x in fills]
        Dt = [[sum(int(mP[x[a], y[b]] and not mO[x[a], y[b]]) for (a, b), (mP, mO) in tabs.items()) for y in fills] for x in fills]
        out[d] = (Ht, Dt)
    return out


def count4(rule, opts, touch, inside, which=0):
    """N = 4.  The 16 chairs are the vertices of the 4-cube graph, which is a 4 x 4 torus (two Gray cycles).  Markings of
    a row (4 chairs in a cycle), then the product of the four transfer matrices between rows.
    -> (markings of a row, markings of 8 chairs on a 3-cube, markings of the block)"""
    S = list(itertools.product((1, -1), repeat=4))
    idx = {s: i for i, s in enumerate(S)}
    gray = [(1, 1), (1, -1), (-1, -1), (-1, 1)]
    ok = {k: v[which] for k, v in inside.items()}
    rows = []
    for u in gray:
        ch = [idx[u + v] for v in gray]
        st = [js for js in itertools.product(range(12), repeat=4)
              if all(ok[ch[k], ch[(k + 1) % 4]][js[k], js[(k + 1) % 4]] for k in range(4))]
        rows.append((ch, np.array(st)))
    Ts = []
    for k in range(4):
        (ca, sa), (cb, sb) = rows[k], rows[(k + 1) % 4]
        T = np.ones((len(sa), len(sb)), dtype=bool)
        for c in range(4):
            assert cb[c] in touch[ca[c]]
            T &= ok[ca[c], cb[c]][sa[:, c][:, None], sb[:, c][None, :]]
        Ts.append(T.astype(np.float64))
    total = float(((Ts[0] @ Ts[1]) * (Ts[2] @ Ts[3]).T).sum())
    assert total < 2 ** 52
    return [len(s) for _, s in rows], int(Ts[0].sum()), int(round(total))


def summary(rule, levels):
    N = rule.N
    occ_by_level = [len(occurring(rule, n)) for n in levels]
    occ = occurring(rule, levels[-1])
    assert occ <= set(rule.P)
    opts, touch, inside, across = contact_tables(rule, occ)
    nf = len(opts[0]) ** 2
    res = dict(rule=rule.name, P_star=len(rule.P), levels=list(levels), occurring=occ_by_level,
               self_inverse_in_P_star=sum(1 for x in rule.P if rule.ch.rel(x, (rule.ch.id, tuple([0] * N))) == x) if False else None,
               inside_per_contact=sorted({(int(mP.sum()), int(mO.sum())) for mP, mO in inside.values()}),
               across_per_contact={str(d): sorted({(int(mP.sum()), int(mO.sum())) for mP, mO in t.values()}) for d, t in across.items()},
               facing_pairs_per_face=len(across[0]), frame_pairs=nf)
    del res["self_inverse_in_P_star"]
    print(f"{rule.name}: |P*| = {len(rule.P)}; kinds occurring in supertiles of level {list(levels)}: {occ_by_level}", flush=True)
    print(f"  inside a block, per contact, of {nf} pairs of frames (in P*, occurring): {res['inside_per_contact']}")
    print(f"  across a face, {len(across[0])} facing pairs of chairs, per pair (in P*, occurring): {res['across_per_contact']}", flush=True)
    return res, opts, touch, inside, across


def run3():
    rule = M.Rule(3)
    res, opts, touch, inside, across = summary(rule, (1, 2, 3, 4, 5))
    fills = fillings3(opts, touch, inside)
    dirs = directors(rule, opts, fills)
    law = face_law3(fills, across)
    res["fillings"] = len(fills)
    res["director_axis_and_rotations_fixing"] = dirs
    res["H_across"] = {str(d): law[d][0] for d in law}
    res["D_across"] = {str(d): law[d][1] for d in law}
    pred = all(law[d][1][x][y] == (len(across[d]) if (x == y and dirs[x][0] != d) else 0) for d in law for x in range(3) for y in range(3))
    res["H_zero_everywhere"] = all(v == 0 for d in law for row in law[d][0] for v in row)
    res["director_law_for_D"] = pred
    print(f"  fillings of the block: {len(fills)}; (axis of the quarter turns, rotations fixing it): {dirs}")
    for d in law:
        print(f"  across axis {d}: H = {law[d][0]}   D = {law[d][1]}")
    print(f"  H = 0 for every pair across every face: {res['H_zero_everywhere']}")
    print(f"  D = {len(across[0])} exactly when the two fillings are equal and their axis is not the axis of the face: {pred}", flush=True)
    return res


def run4(k=0):
    rule = M.Rule(4, k)
    res, opts, touch, inside, across = summary(rule, (1, 2, 3, 4) if k == 0 else (1, 2, 3))
    rows, cube3, total = count4(rule, opts, touch, inside, 0)
    rows_o, cube3_o, total_o = count4(rule, opts, touch, inside, 1)
    res.update(markings_of_a_cycle_of_4_chairs=rows, markings_of_8_chairs_on_a_3cube=cube3, markings_of_the_block=total,
               markings_of_the_block_occurring_only=total_o, bound_12_to_the_8=12 ** 8, more_than_bound=total > 12 ** 8)
    mO = across[0][sorted(across[0])[0]][1]
    res["across_distinct_rows"] = len({tuple(r) for r in mO.astype(int)})
    print(f"  markings of a cycle of 4 chairs: {rows}; of 8 chairs on a 3-cube: {cube3}; of the block: {total}"
          f" (with occurring kinds only: {total_o}); 12^8 = {12 ** 8}", flush=True)
    return res


def tests():
    rule = M.Rule(3)
    occ = occurring(rule, 2)
    assert len(occ) == 30 and occ == occurring(rule, 3) and occ < set(rule.P)
    opts, touch, inside, across = contact_tables(rule, occ)
    fills = fillings3(opts, touch, inside)
    assert len(fills) == 3 == M.count_block(rule)[0]
    assert sorted(a for a, k in directors(rule, opts, fills)) == [0, 1, 2]
    law = face_law3(fills, across)
    assert all(v == 0 for d in law for row in law[d][0] for v in row)
    r4 = M.Rule(4, 0)
    o4 = occurring(r4, 2)
    opts, touch, inside, across = contact_tables(r4, o4)
    rows, cube3, total = count4(r4, opts, touch, inside)
    # the transfer matrix against a direct count on 8 chairs
    S = list(itertools.product((1, -1), repeat=4))
    sub = [i for i, s in enumerate(S) if s[0] == 1]
    cnt = {(): 1}
    for a in sub:
        new = {}
        for st, c in cnt.items():
            for j in range(12):
                if all(inside[b, a][0][st[sub.index(b)], j] for b in touch[a] if b in sub and sub.index(b) < len(st)):
                    new[st + (j,)] = c
        cnt = new
    assert len(cnt) == cube3
    print("m1_block tests passed: 30 of 44 kinds occur (N = 3); 3 fillings with three different axes; H = 0 across every face;")
    print(f"  N = 4: the transfer matrix agrees with a direct count on 8 chairs ({cube3})")


if __name__ == "__main__":
    if "--tests" in sys.argv:
        tests()
        sys.exit(0)
    res = [run3(), run4(0), run4(1), run4(5)]
    json.dump(res, open(os.path.join(HERE, "results_block.json"), "w"), indent=1)
