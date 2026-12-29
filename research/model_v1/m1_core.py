"""
m1_core.py -- model_v1, stage S0: rules, patches, contacts, violations, re-markings, the block.

Definitions as in PLAN.md, Section 2.  chairN.py, cert3.py and cert6.py are imported unchanged.

  python3 research/model_v1/m1_core.py --tests      (about 40 s the first time: the N = 4 closure is computed and cached)

  Rule(N, k)        N = 3: the certified assignment of the paper; N = 4: class k of n4/candidates4.py
    .P              the closed set of relative poses (frozenset)
    .good(A, B)     the contact of two touching tiles is in P*
    .remarks(T)     the poses with the same cells as T: T's frame times an even permutation of its own axes
  Patch(rule, tiles)  or  Patch.level(rule, n)
    .nb[i]          the tiles that tile i touches (shares a facet of a cell with)
    .interior[i]    every facet of tile i is covered by a tile of the patch
    .H(over)        the number of contacts that are not good; over = {i: pose} replaces some tiles' poses (same cells)
    .bad(i, pose, over)   the contacts of tile i, given pose, that are not good
  block(rule)       the 2^N chairs of the block {0..3}^N minus its corners: options for each, and which touch
  count_block(rule) the number of markings of the block with H = 0 (None if the frontier passes the cap)
"""
import itertools
import json
import os
import sys
import time
import warnings

warnings.simplefilter("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "n4"))
import cert3
import cert6
from chairN import Chair, compose, det, vadd
import candidates4

cert6.log = cert3.log = lambda *a: None
CACHE = os.path.join(HERE, "cache")
N3 = {'0': (0, 1, 2), (0, 0, 0): (0, 1, 2), (0, 0, 1): (0, 2, 1), (0, 1, 0): (2, 1, 0), (0, 1, 1): (1, 2, 0),
      (1, 0, 0): (1, 0, 2), (1, 0, 1): (0, 1, 2), (1, 1, 0): (2, 0, 1)}


def sign(p):
    s = 1
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


def conjugate3(frames, g):
    """The N = 3 assignment conjugated by the axis permutation g: pi'_{g v} = g pi_v g^-1."""
    inv = tuple(sorted(range(3), key=lambda i: g[i]))
    out = {'0': frames['0']}
    for v, p in frames.items():
        if v == '0':
            continue
        out[tuple(v[inv[i]] for i in range(3))] = tuple(g[p[inv[i]]] for i in range(3))
    return out


class Rule:
    def __init__(self, N, k=0, frames=None, name=None):
        self.N, self.k = N, k
        self.frames = frames if frames is not None else (N3 if N == 3 else candidates4.classes()[k])
        self.name = name or ("N3" if N == 3 and frames is None else "N4_class%d" % k if frames is None else "custom")
        self.ch = Chair(N, self.frames)
        self.P = self._closed_set(use_cache=frames is None)
        self.R = cert3.Rules(self.ch, self.ch.local_cubes, self.P)
        self.origin = (self.ch.id, tuple([0] * N))
        self.even = [(p, tuple([1] * N)) for p in itertools.permutations(range(N)) if sign(p) == 1]
        self._good = {}

    def _closed_set(self, use_cache):
        path = os.path.join(CACHE, "P_%s.json" % self.name)
        if use_cache and os.path.exists(path):
            return frozenset(((tuple(p), tuple(s)), tuple(t)) for (p, s), t in json.load(open(path)))
        P, hist, status, cand = cert6.closure(self.ch, cert6.subgroup(self.N, 'trivial'))
        assert status == 'closed', "the assignment is not coarsening-closed"
        if use_cache:
            os.makedirs(CACHE, exist_ok=True)
            json.dump(sorted([[list(g[0]), list(g[1])], list(t)] for g, t in P), open(path, "w"))
        return frozenset(P)

    def good(self, A, B):
        r = self.ch.rel(A, B)
        return r in self.P

    def remarks(self, T):
        return [(compose(T[0], q), T[1]) for q in self.even]

    def cubes(self, T):
        return self.R.cubes(T)


class Patch:
    def __init__(self, rule, tiles):
        self.rule, self.tiles = rule, list(tiles)
        dirs = rule.ch.dirs
        occ = {}
        self.cells = []
        for i, T in enumerate(self.tiles):
            cs = rule.cubes(T)
            self.cells.append(cs)
            for c in cs:
                assert c not in occ, "tiles overlap"
                occ[c] = i
        self.occ = occ
        self.nb, self.interior = [], []
        for i, cs in enumerate(self.cells):
            nb, inside = set(), True
            for c in cs:
                for d in dirs:
                    x = vadd(c, d)
                    if x in cs:
                        continue
                    j = occ.get(x)
                    if j is None:
                        inside = False
                    else:
                        nb.add(j)
            self.nb.append(sorted(nb))
            self.interior.append(inside)

    @classmethod
    def level(cls, rule, n):
        return cls(rule, rule.ch.patch(n))

    def pose(self, i, over=None):
        return over[i] if over and i in over else self.tiles[i]

    def bad(self, i, pose=None, over=None):
        """The neighbours j of tile i whose contact with it is not good."""
        A = pose if pose is not None else self.pose(i, over)
        return [j for j in self.nb[i] if not self.rule.good(A, self.pose(j, over))]

    def H(self, over=None):
        """The number of contacts (unordered pairs of touching tiles) that are not good."""
        if not over:
            return sum(1 for i in range(len(self.tiles)) for j in self.nb[i] if j > i and not self.rule.good(self.tiles[i], self.tiles[j]))
        base = getattr(self, "_H0", None)
        if base is None:
            base = self._H0 = self.H()
        touched = set(over)
        pairs = {(min(i, j), max(i, j)) for i in touched for j in self.nb[i]}
        before = sum(1 for i, j in pairs if not self.rule.good(self.tiles[i], self.tiles[j]))
        after = sum(1 for i, j in pairs if not self.rule.good(self.pose(i, over), self.pose(j, over)))
        return base - before + after

    def ball(self, i, r):
        """The tiles within r contacts of tile i (r = 0: the tile itself)."""
        seen, frontier = {i}, [i]
        for _ in range(r):
            nxt = []
            for a in frontier:
                for b in self.nb[a]:
                    if b not in seen:
                        seen.add(b)
                        nxt.append(b)
            frontier = nxt
        return seen

    def depth(self):
        """For each tile, the number of contacts to the nearest tile that is not interior (0 for those)."""
        d = [0 if not inside else None for inside in self.interior]
        frontier = [i for i, x in enumerate(d) if x == 0]
        k = 0
        while frontier:
            k += 1
            nxt = []
            for a in frontier:
                for b in self.nb[a]:
                    if d[b] is None:
                        d[b] = k
                        nxt.append(b)
            frontier = nxt
        return d


def orientations(rule):
    """The number of frames reached by products of child frames (the orientations that occur in the tiling)."""
    gens = [h for h, tau in rule.ch.children]
    G, frontier = {rule.ch.id}, [rule.ch.id]
    while frontier:
        nxt = []
        for g in frontier:
            for h in gens:
                x = compose(g, h)
                if x not in G:
                    G.add(x)
                    nxt.append(x)
        frontier = nxt
    return G


def block(rule):
    """The block {0..3}^N minus its corners.  -> (opts, touch): opts[a] the admissible-by-chirality poses of chair a (the
    orthant s has pose ((pi, s), (2,...,2)) with sign(pi) = prod(s)); touch[a] the chairs that chair a touches."""
    N = rule.N
    t = tuple([2] * N)
    opts = []
    for s in itertools.product((1, -1), repeat=N):
        pr = 1
        for x in s:
            pr *= x
        opts.append([((p, s), t) for p in itertools.permutations(range(N)) if sign(p) == pr])
    P = Patch(rule, [o[0] for o in opts])
    assert sum(len(c) for c in P.cells) == 4 ** N - 2 ** N
    for a, o in enumerate(opts):
        assert all(rule.cubes(x) == P.cells[a] for x in o)
    return opts, P.nb


def count_block(rule, cap=3_000_000):
    """The number of markings of the block with every contact good, by a frontier dynamic programme.
    -> (count or None, chairs placed when the frontier passed cap)."""
    opts, touch = block(rule)
    n = len(opts)
    ok = {(a, b): [[rule.good(A, B) for B in opts[b]] for A in opts[a]] for a in range(n) for b in touch[a] if b > a}
    last = [max(touch[a] + [a]) for a in range(n)]
    states, live = {(): 1}, []
    for k in range(n):
        new = {}
        nb = [(i, a) for i, a in enumerate(live) if a in touch[k]]
        for st, cnt in states.items():
            for j in range(len(opts[k])):
                if all(ok[(a, k)][st[i]][j] for i, a in nb):
                    new[st + (j,)] = new.get(st + (j,), 0) + cnt
        live2 = live + [k]
        keep = [i for i, a in enumerate(live2) if last[a] > k]
        states = {}
        for st, cnt in new.items():
            key = tuple(st[i] for i in keep)
            states[key] = states.get(key, 0) + cnt
        live = [live2[i] for i in keep]
        if len(states) > cap:
            return None, k + 1
    return sum(states.values()), n


def tests():
    t0 = time.time()
    r3 = Rule(3)
    assert len(r3.P) == 44 and len(r3.even) == 3
    assert all(r3.ch.rel(p, r3.origin) in r3.P for p in r3.P), "P* is not closed under inversion"
    assert len(orientations(r3)) == 24
    assert count_block(r3) == (3, 8)
    p = Patch.level(r3, 3)
    assert len(p.tiles) == 512 and p.H() == 0 and all(det(T[0]) == 1 for T in p.tiles)
    inter = [i for i in range(512) if p.interior[i]]
    assert len(inter) == 225 and sorted({len(p.nb[i]) for i in inter}) == [7, 8]
    assert all(sum(1 for A in r3.remarks(p.tiles[i]) if not p.bad(i, A)) == 1 for i in inter)
    # good() against cert3.Rules.pair_ok on every pair of a level-2 patch, with every re-marking of one of the two
    p2 = Patch.level(r3, 2)
    for i in range(len(p2.tiles)):
        for j in range(len(p2.tiles)):
            if i == j:
                continue
            for A in r3.remarks(p2.tiles[i]):
                ok = r3.R.pair_ok(A, p2.tiles[j])
                assert ok == (r3.good(A, p2.tiles[j]) if j in p2.nb[i] else True), (i, j)
    # H with replaced poses against a recount from scratch
    over = {inter[0]: r3.remarks(p.tiles[inter[0]])[1], inter[5]: r3.remarks(p.tiles[inter[5]])[2]}
    q = Patch(r3, [p.pose(i, over) for i in range(512)])
    assert p.H(over) == q.H() > 0
    # the three certified assignments have three different closed sets, of 44 poses each
    cyc = [conjugate3(N3, g) for g in ((1, 2, 0), (2, 0, 1))]
    others = [Rule(3, frames=f) for f in cyc]
    assert all(len(o.P) == 44 for o in others) and len({r3.P, others[0].P, others[1].P}) == 3
    print("N = 3: |P*| = 44, closed under inversion; 24 orientations; 3 markings of the block; level 3: 512 tiles, H = 0, all")
    print("  rotations, 225 interior with 7 or 8 neighbours and one admissible frame each; good() agrees with cert3.Rules.pair_ok;")
    print("  the two conjugate solutions have their own closed sets of 44 poses  (%.0f s)" % (time.time() - t0))
    t0 = time.time()
    r4 = Rule(4, 0)
    assert len(r4.P) == 228 and len(r4.even) == 12 and len(orientations(r4)) == 192
    assert all(r4.ch.rel(x, r4.origin) in r4.P for x in r4.P)
    p = Patch.level(r4, 3)
    inter = [i for i in range(len(p.tiles)) if p.interior[i]]
    assert len(p.tiles) == 4096 and p.H() == 0 and all(det(T[0]) == 1 for T in p.tiles)
    assert len(inter) == 1362 and sorted({len(p.nb[i]) for i in inter}) == [9, 10, 16]
    assert all(sum(1 for A in r4.remarks(p.tiles[i]) if not p.bad(i, A)) == 1 for i in inter)
    opts, touch = block(r4)
    assert len(opts) == 16 and all(len(o) == 12 for o in opts) and all(len(x) == 4 for x in touch)
    print("N = 4, class 0: |P*| = 228, closed under inversion; 192 orientations; level 3: 4096 tiles, H = 0, all rotations,")
    print("  1362 interior with 9, 10 or 16 neighbours and one admissible frame each; the block: 16 chairs, 12 frames each,")
    print("  each touching 4 others  (%.0f s)" % (time.time() - t0))
    print("m1_core tests passed")


if __name__ == "__main__":
    if "--tests" in sys.argv:
        tests()
    else:
        print(__doc__)
