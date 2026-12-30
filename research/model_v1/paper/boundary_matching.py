"""Free bits of a disc of Spectre tiles against the tiles its boundary touches (table tab:discs of chair_directors.tex).

For the graph state of the meeting graph, S is the GF(2) rank of the matrix of pairs that cross the boundary.  A rank is at most the
largest number of crossing pairs that share no tile (a matching).  In all ten discs the two are equal.
python3 boundary_matching.py PATH_TO_spectre-monotile-py   (needs numpy, scipy; writes boundary_matching.json)"""
import json
import os
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

ROOT = os.path.abspath(sys.argv[1])
sys.path[:0] = [os.path.join(ROOT, "research", "toymodel_v20"), ROOT]
import t20_area as A  # noqa: E402

rows, rank = [], A.cut_rank


def spy(nbrs, inside):
    s, ins = int(rank(nbrs, inside)), set(inside)
    e = [(a, b) for a in inside for b in nbrs[a] if b not in ins]
    i, o = (sorted({x[k] for x in e}) for k in (0, 1))
    m = csr_matrix((np.ones(len(e)), ([i.index(a) for a, _ in e], [o.index(b) for _, b in e])), shape=(len(i), len(o)))
    rows.append({"tiles": len(ins), "pairs_cut": len(e), "touched_inside": len(i), "touched_outside": len(o),
                 "matching": int((maximum_bipartite_matching(m) >= 0).sum()), "S": s})
    return s


A.cut_rank = spy
A.spectre()
for r in rows:
    print(r)
assert all(r["S"] == r["matching"] for r in rows)
json.dump(rows, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "boundary_matching.json"), "w"), indent=1)
