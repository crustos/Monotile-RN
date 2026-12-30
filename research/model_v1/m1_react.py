"""
m1_react.py -- model_v1, stage S5d: directors that act on the geometry of the 3+1 engine.

Builds causal.c of spectre-monotile-py (research/toymodel_v16) with c/matter.inc inserted.  Give the path of that repository first:

  python3 research/model_v1/m1_react.py PATH --tests
  python3 research/model_v1/m1_react.py PATH scan       share of odd edges against J, for 0, 1, 2, 4, 8 copies
  python3 research/model_v1/m1_react.py PATH seeds      the noise from run to run, for 0, 1 and 8 copies
  python3 research/model_v1/m1_react.py PATH vertices   control with fewer vertices as well (k2t of the engine), so that edges hold more cubes
  python3 research/model_v1/m1_react.py PATH control    the same with the smoothing term put in by hand
"""
import json
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.join(HERE, "cache", "causal_matter")


def build(path):
    d = os.path.join(path, "research", "toymodel_v16")
    s = open(os.path.join(d, "causal.c")).read()

    def sub(a, b, n=1):
        nonlocal s
        assert s.count(a) == n, (s.count(a), a)
        s = s.replace(a, b)
    sub("typedef struct {\n    HMap cub;", "#define NCMAX 8\ntypedef struct {\n    unsigned char (*q)[NCMAX];   /* directors, S5d */\n    HMap cub;")
    sub("s->ids = malloc(s->cap * sizeof(int)); }", "s->ids = malloc(s->cap * sizeof(int)); s->q = malloc(s->cap * NCMAX); }")
    sub("s->ids = realloc(s->ids, s->cap * sizeof(int)); }", "s->ids = realloc(s->ids, s->cap * sizeof(int)); s->q = realloc(s->q, s->cap * NCMAX); }")
    sub("int li = s->n++; memcpy(s->lab[li], lab, 8 * sizeof(int));", "int li = s->n++; memset(s->q[li], 0, NCMAX); memcpy(s->lab[li], lab, 8 * sizeof(int));")
    sub("if (li != last) { memcpy(s->lab[li]", "if (li != last) { memcpy(s->q[li], s->q[last], NCMAX); memcpy(s->lab[li]")
    sub("static int is_inverse(const Move *a, const Move *b) {", '#include "matter.inc"\nstatic int is_inverse(const Move *a, const Move *b) {')
    # the three single-slice updates of po = 1
    ids = {"po_insert": ("mv.rid, mv.nr", "mv.cid, mv.nc"), "po_delete": ("a.cid, a.nc", "a.rid, a.nr"),
           "po_shift": ("forward ? mv.rid : mv.cid, forward ? mv.nr : mv.nc", "forward ? mv.cid : mv.rid, forward ? mv.nc : mv.nr")}
    for f, (old, new) in ids.items():
        i = s.index(f"static int {f}(")
        j = s.index("\n}\n", i)
        b = s[i:j]
        k = b.index("if (!try_apply(")
        b = b[:k] + f"mt_before(s, {old});\n    " + b[k:]
        b, n = re.subn(r"(apply\(s, &\w+, \w+\);) return 0;", r"\1 mt_restore(s); return 0;", b)
        assert n == 2, (f, n)
        b, n = re.subn(r"- dS;\n", f"- dS + mt_after(s, {new});\n", b)
        assert n == 1, (f, n)
        b, n = re.subn(r"(if \(logA >= 0 \|\| runif\(\) < exp\(logA\)\) \{)", r"\1 mt_accept(s);", b)
        assert n == 1
        s = s[:i] + b + s[j:]
    sub("static void update(void) {\n", "static void update_geo(void) {\n")
    sub("/* ------------------------------------------------------------------ checks */",
        "static void update(void) { update_geo(); if (NC) for (int k = 0; k < MSPIN; k++) mt_spin(&K[rint_(T)]); }\n/* ------------------------------------------------------------------ checks */")
    sub("for (int f = 0; f < 8; f++) sl_add(&K[t], f, FV[f]); }", 'for (int f = 0; f < 8; f++) sl_add(&K[t], f, FV[f]); }\n'
        '    if (getenv("MATTER")) { if (sscanf(getenv("MATTER"), "%d %lf %d", &NC, &MJ, &MNAIVE) < 2 || NC > NCMAX || PO != 1) die("MATTER"); for (int k = 0; k < 64; k++) MB[k] = exp(-MJ * k); }')
    mark = "            fflush(stdout);\n        }\n    }\n    if (docheck) check_all();"
    sub(mark, "            mt_print(K, T);\n" + mark)
    os.makedirs(os.path.join(HERE, "cache"), exist_ok=True)
    c = EXE + ".c"
    open(c, "w").write(s)
    subprocess.run(["gcc", "-O3", "-march=native", "-I", d, "-I", os.path.join(HERE, "c"), "-o", EXE, c, "-lm"], check=True)


def run(copies, J, T=10, N4=2000, delta=-1.0, g=0.0, k2t=0.5, k4="-", therm=2000, meas=2000, every=20, seed=1, naive=0, check=0, eps=None, timeout=None):
    env = dict(os.environ, CAUSAL_THIN="1", CAUSAL_DELTA=str(delta))
    if copies:
        env["MATTER"] = f"{copies} {J} {naive}"
    if g:
        env["CAUSAL_G"] = str(g)
    a = [EXE, T, N4, 1, k2t, k4, eps or 4.0 / N4, therm, meas, every, 0, 0, seed, check, 1]
    o = subprocess.run([str(x) for x in a], env=env, capture_output=True, text=True, timeout=timeout)
    assert o.returncode == 0, o.stderr[-500:]
    return o.stdout


def read(o):
    """-> per measurement: cubes in all slices; and the rows of the slices of 60 cubes or more"""
    P = np.array([sum(map(int, l.split()[1:])) for l in o.splitlines() if l.startswith("P ")])
    Y, m = [], -1
    for l in o.splitlines():
        if l.startswith("P "):
            m += 1
        elif l.startswith("Y "):
            Y.append([m] + [float(x) for x in l.split()[1:]])
    return P, np.array(Y)


def tests(path):
    build(path)
    # a small history that mixes (T = 3, delta = 1, k4 = 4): no matter against J = 0, and the sum over the directors of new cubes
    # against drawing them blindly (naive).  At other couplings small histories stick in one state and cannot be compared.
    def stat(k):
        P = read(run(**dict(dict(T=3, N4=40, delta=1.0, k4="4", therm=2000, meas=60000, every=5, eps=1e-4), **k)))[0].astype(float)
        b = P[:len(P) // 20 * 20].reshape(20, -1).mean(1)
        return b.mean(), max(b.std(ddof=1) / 20 ** 0.5, 0.05)
    with ThreadPoolExecutor(2) as ex:
        r = list(ex.map(stat, [dict(copies=0, J=0), dict(copies=2, J=0.0), dict(copies=1, J=1.0), dict(copies=1, J=1.0, naive=1, seed=2)]))
    print("  cubes in all slices:", [(round(float(a), 2), round(float(b), 2)) for a, b in r])
    for i, j in ((0, 1), (2, 3)):
        assert abs(r[i][0] - r[j][0]) < 4.5 * np.hypot(r[i][1], r[j][1]), (r[i], r[j])
    run(2, 2.0, T=6, N4=1000, therm=100, meas=100, every=20, check=1)            # the engine's own checks of every slice and step
    print("m1_react tests passed: J = 0 leaves the geometry alone; two ways of sampling the joint weight agree; engine checks pass")


def summary(o, **k):
    P, Y = read(o)
    row = dict(k, cubes_in_slices=round(float(P.mean()), 1))
    if len(Y) == 0:
        return dict(row, slices=0)
    n = int(Y[:, 0].max()) + 1
    half = [Y[Y[:, 0] < n / 2], Y[Y[:, 0] >= n / 2]]
    odd = lambda y: float(y[:, 4].sum() / y[:, 3].sum())
    acc = [l.split() for l in o.splitlines() if l.startswith("A ")][:4]
    row["acceptance"] = {a[1]: round(int(a[3]) / max(1, int(a[2])), 5) for a in acc}
    row.update(slices=len(Y), mean_size=round(float(Y[:, 2].mean()), 1), odd=round(odd(Y), 4), odd_halves=[round(odd(h), 4) if len(h) else None for h in half],
               mean_degree=round(float(12 * Y[:, 2].sum() / Y[:, 3].sum()), 3), D_per_cube=round(float(Y[:, 6].sum() / Y[:, 2].sum()), 4))
    if Y[0, 7] >= 0:
        big = Y[:, 2] >= np.median(Y[:, 2])
        row["n_overlap2_small_large"] = [[round(float(Y[m, 2].mean())), round(float(Y[m, 7].mean()), 2)] for m in (~big, big) if m.any()]
    return row


def scan(jobs, name, workers=2):
    res = []

    def one(k):
        return summary(run(**k), **k)
    with ThreadPoolExecutor(workers) as ex:
        for r in ex.map(one, jobs):
            res.append(r)
            print(json.dumps(r), flush=True)
            json.dump(res, open(os.path.join(HERE, name), "w"), indent=1)
    return res


SCAN = [dict(copies=0, J=0.0, therm=t, meas=m) for t, m in ((3000, 3000),)] + \
       [dict(copies=c, J=J, therm=t, meas=t) for c, t in ((1, 3000), (2, 3000), (4, 2000), (8, 1500)) for J in (1.0, 2.5, 5.0)]
SEEDS = [dict(copies=c, J=J, therm=t, meas=t, seed=k) for c, J, t in ((0, 0.0, 3000), (1, 2.5, 3000), (8, 2.5, 1500)) for k in (2, 3, 4, 5)]
CONTROL = [dict(copies=2, J=2.5, g=g, therm=3000, meas=3000) for g in (0.05, 0.1, 0.2, 0.4, 0.8)]
VERTICES = [dict(copies=2, J=2.5, g=g, k2t=k, therm=2500, meas=2500) for k, g in ((-1.0, 0.0), (-3.0, 0.0), (-1.0, 0.2), (-3.0, 0.2))]


if __name__ == "__main__":
    if "--tests" in sys.argv:
        tests(sys.argv[1])
    if "scan" in sys.argv:
        build(sys.argv[1])
        scan(SCAN, "results_react_scan.json")
    if "seeds" in sys.argv:
        build(sys.argv[1])
        scan(SEEDS, "results_react_seeds.json")
    if "vertices" in sys.argv:
        build(sys.argv[1])
        scan(VERTICES, "results_react_vertices.json")
    if "control" in sys.argv:
        build(sys.argv[1])
        scan(CONTROL, "results_react_control.json")
