"""
m1_lapse.py -- model_v1, stage S9: a lapse on the directors (strips, with the states of m1_first.py).

  local     H = -1/2 ln T^2 in linked clusters, and the spread of each in the ground state
  layers    extra layers of cubes over l columns only: a local rate of events; contrast: agreement only
  answer    R(q), the matter's answer to a lapse 1 + phi cos(q k), with H cut at three columns
  fall      eps(0) eps''(0) for the lightest excitations, from T itself

  python3 research/model_v1/m1_lapse.py --run NAME     results in results_lapse.json, resumes
  python3 research/model_v1/m1_lapse.py --tests
"""
import json
import os
import sys
import time

import m1_first as F
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def log_step(st, n):
    """-1/2 ln T^2 on an open strip of n columns, dense."""
    T = F.dense(st, n)
    w, v = np.linalg.eigh((T + T.T) / 2)
    return -(v * np.log(abs(w))) @ v.T


def clusters(st, nmax):
    """phi[l]: what l neighbouring columns add to H beyond all shorter pieces."""
    d, phi = st.d, {}
    for n in range(1, nmax + 1):
        h = log_step(st, n)
        for m in range(1, n):
            for a in range(n - m + 1):
                # subtract 1 (x) phi (x) 1 in place, along the diagonals of the outer indices
                h = h.reshape(d ** a, d ** m, d ** (n - m - a), d ** a, d ** m, d ** (n - m - a))
                i, j = np.meshgrid(range(d ** a), range(d ** (n - m - a)), indexing="ij")
                h[i, :, j, i, :, j] -= phi[m]
                h = h.reshape(d ** n, d ** n)
        phi[n] = h
    return phi


def place(A, i):
    """Centre of a right-canonical state moved to site i."""
    A = list(A)
    for k in range(i):
        d, a, b = A[k].shape
        q, r = np.linalg.qr(A[k].reshape(d * a, b))
        A[k] = q.reshape(d, a, -1)
        A[k + 1] = np.einsum("ab,sbc->sac", r, A[k + 1])
    return A


def window(A, i, l):
    """State as a matrix (l columns from i on) x (rest)."""
    B = place(A, i)
    v = B[i].transpose(0, 1, 2)
    for k in range(i + 1, i + l):
        v = np.einsum("sab,tbc->stac", v, B[k], optimize=True).reshape(-1, v.shape[1], B[k].shape[2])
    return v.reshape(v.shape[0], -1)


def local(J, N, chi, lmax, model=None):
    """Spread (standard deviation) of each cluster in the middle of the ground state.  model "row": one cube wide."""
    st = F.Ising(J) if model == "ising" else F.Strip(J, 1 if model == "row" else 2)
    A, e, lost = F.ground(st, N, chi, sweeps=16, tol=1e-7)
    A, _ = F.right_canonical(A)
    phi = clusters(st, lmax)
    out = {}
    for l, h in phi.items():
        v = window(A, N // 2 - l // 2, l)
        x = h @ v
        m = (v * x).sum()
        out[l] = {"mean": m, "spread": float(np.sqrt((x * x).sum() - m * m)), "norm": float(abs(np.linalg.eigvalsh(h)).max()) if len(h) < 3000 else None}
    return {"S_bits": e, "lost": lost, "clusters": out}


# --- steps that act on some columns only ---------------------------------------------------------------------------------
class Part:
    """Tables for each bond R[i] (column i to i + 1) and column M[i]."""

    def __init__(self, st, N, lo, hi, kind):
        d = st.d
        one, eye = np.ones((d, d)), np.eye(d)
        inside = [lo <= i < hi for i in range(N)]
        self.d = d
        if kind == "layer":                                              # one layer of cubes over the columns lo..hi-1
            self.M = [st.M if x else eye for x in inside]
            self.R = [st.R if inside[i] and inside[i + 1] else one for i in range(N - 1)]
        else:                                                            # agreement between columns only
            self.M = [eye] * N
            self.R = [st.R ** .5 if inside[i] and inside[i + 1] else one for i in range(N - 1)]


def apply(P, A, chi, cut=1e-18):
    """Like m1_first.step for tables that depend on the place.  A right-canonical, centre on 0."""
    N, d = len(A), P.d
    B = list(A)
    LE, RE, ln, rn = [None] * N, [None] * N, np.zeros(N), np.zeros(N)
    LE[0], RE[N - 1] = F.edge(d), F.edge(d)
    for i in range(N - 1, 0, -1):
        E = F.grow(RE[i], F.turn(B[i]), F.turn(A[i]), P.R[i - 1].T, P.M[i])
        m = abs(E).max()
        RE[i - 1], rn[i - 1] = E / m, rn[i] + np.log(m)
    lost = 0
    for i, way in [(i, 1) for i in range(N - 1)] + [(i, 0) for i in range(N - 2, -1, -1)]:
        psi = F.two(F.wrap(LE[i], P.M[i]), F.wrap(RE[i + 1], P.M[i + 1]), np.einsum("sac,tcb->satb", A[i], A[i + 1], optimize=True), P.R[i], None)
        U, S, V, e = F.split(psi, chi, cut)
        lost = max(lost, e)
        if way:
            B[i], B[i + 1] = U, S[None, :, None] * V
            E = F.grow(LE[i], U, A[i], P.R[i], P.M[i])
            m = abs(E).max()
            LE[i + 1], ln[i + 1] = E / m, ln[i] + np.log(m)
        else:
            B[i], B[i + 1] = U * S, V
            E = F.grow(RE[i + 1], F.turn(V), F.turn(A[i + 1]), P.R[i].T, P.M[i + 1])
            m = abs(E).max()
            RE[i], rn[i] = E / m, rn[i + 1] + np.log(m)
    n = np.linalg.norm(B[0])
    B[0] = B[0] / n
    return B, np.log(n) + ln[0] + rn[1], lost


def layers(J, N, chi, ls=(4, 8, 16, 24, 32), model=None):
    """G(l) = ln<X^2> - 2 ln<X> for X = (one partial step)^2 over the l middle columns."""
    st = F.Ising(J) if model == "ising" else F.Strip(J, 2)
    A, e, lost = F.ground(st, N, chi, sweeps=16, tol=1e-8)
    A, _ = F.right_canonical(A)
    rows = []
    for kind in ("layer", "agree"):
        for l in ls:
            P = Part(st, N, N // 2 - l // 2, N // 2 - l // 2 + l, kind)
            B, a, x = apply(P, A, chi)
            B, b, y = apply(P, B, chi)
            rows.append({"kind": kind, "l": l, "G": 2 * (a + b) - 4 * a, "lnX": 2 * a, "lost": max(x, y)})
    return {"S_bits": e, "lost": lost, "rows": rows}


# --- ground states of H cut at three columns, with a lapse -----------------------------------------------------------------
def pieces(st):
    """H = sum over k of h3[k, k+1, k+2], with the shorter clusters shared out; the ends get what is left.
    -> phi (dict); the terms on a chain are made in terms()."""
    return clusters(st, 3)


def terms(phi, N, lapse):
    """Three-column terms h[k], k = 0..N-3, of sum_I lapse(centre of I) phi_I."""
    d = len(phi[1])
    I = np.eye(d)
    p1, p2 = phi[1], phi[2]
    T = []
    for k in range(N - 2):
        h = lapse(k + 1) * phi[3]
        # columns: each belongs to the terms that contain it; give column k to term k, the last two to the last term
        h = h + lapse(k) * np.kron(p1, np.eye(d * d)) + lapse(k + .5) * np.kron(p2, I)
        if k == N - 3:
            h = h + lapse(k + 1) * np.kron(np.kron(I, p1), I) + lapse(k + 2) * np.kron(np.eye(d * d), p1) + lapse(k + 1.5) * np.kron(I, p2)
        T.append(h)
    return T


def chain(T, N, d, chi, A=None, sweeps=20, tol=1e-9, ncv=6, avoid=None):
    """Lowest state of sum_k T[k] (three columns each), two-site DMRG.  HL[i] acts on (bond left of i, s_i, s_{i+1}) and holds
    all terms on columns <= i+1; HR[i] acts on (s_i, s_{i+1}, bond right of i+1) and holds all terms on columns >= i.
    avoid: a state that is pushed up by 5, to reach the next one."""
    rng = np.random.default_rng(0)
    if A is None:
        A = [np.ones((d, 1, 1)) * (1 + .1 * rng.random((d, 1, 1))) for _ in range(N)]
        A = [a / np.linalg.norm(a) for a in A]
    else:
        A, _ = F.right_canonical(A)
        A = list(A)
    HL, HR = [None] * N, [None] * N
    HL[0] = np.zeros((d * d, d * d))
    HR[N - 2] = np.zeros((d * d, d * d))

    XL, XR = [None] * N, [None] * N                                       # small parts: the expanded blocks are kept for one place only

    def left(i):                                                          # HL[i+1] from HL[i], isometry A[i], term T[i]
        U = A[i]
        _, a, b = U.shape
        h = HL[i].reshape(a, d, d, a, d, d)
        # HL[i] on (a, s, t) -> project (a, s) on b: on (b, t); then add T[i] on (s, t, u) projected
        x = np.einsum("asteuv,uec->astcv", h, U, optimize=True)
        XL[i + 1] = np.einsum("sab,astcv->btcv", U, x, optimize=True)     # (b, t ; c, v)
        HL[i] = None
        open_left(i)

    def open_left(i):
        U, x = A[i], XL[i + 1]
        b = U.shape[2]
        r = np.zeros((b, d, d, b, d, d))
        for u in range(d):
            r[:, :, u, :, :, u] += x
        if i + 2 < N:
            t = T[i].reshape(d, d, d, d, d, d)                            # s t u ; s' t' u'
            y = np.einsum("sab,eac->sebc", U, U, optimize=True)           # s, s' -> b, c
            r += np.einsum("sebc,stuevw->btucvw", y, t, optimize=True)
        HL[i + 1] = r.reshape(b * d * d, b * d * d)

    def right(i):                                                         # HR[i-1] from HR[i], isometry A[i+1], term T[i-1]
        V = A[i + 1]
        _, a, b = V.shape
        h = HR[i].reshape(d, d, b, d, d, b)                               # s_i, s_{i+1}, bond
        x = np.einsum("stbuve,vce->stbuc", h, V, optimize=True)
        XR[i - 1] = np.einsum("tab,stbuc->sauc", V, x, optimize=True)     # (s_i, a ; u, c)
        HR[i] = None
        open_right(i)

    def open_right(i):
        V, x = A[i + 1], XR[i - 1]
        a = V.shape[1]
        r = np.zeros((d, d, a, d, d, a))
        for s in range(d):
            r[s, :, :, s, :, :] += x
        t = T[i - 1].reshape(d, d, d, d, d, d)
        y = np.einsum("uab,wcb->uwac", V, V, optimize=True)
        r += np.einsum("uwac,stuevw->staevc", y, t, optimize=True)
        HR[i - 1] = r.reshape(d * d * a, d * d * a)
    for i in range(N - 2, 0, -1):
        right(i)
    if avoid is not None:
        avoid, _ = F.right_canonical(avoid)
        OL, OR = [np.eye(1)] * N, [np.eye(1)] * N                         # overlaps (new state, avoided state)
        for i in range(N - 1, 0, -1):
            OR[i - 1] = np.einsum("sab,bc,sdc->ad", A[i], OR[i], avoid[i], optimize=True)
    last, es = None, []
    for sw in range(sweeps):
        c = min(chi, 16 * 2 ** sw) if A[N // 2].shape[1] < chi else chi
        lost = 0
        for i, way in [(i, 1) for i in range(N - 1)] + [(i, 0) for i in range(N - 2, -1, -1)]:
            psi = np.einsum("sac,tcb->satb", A[i], A[i + 1], optimize=True)
            _, a, _, b = psi.shape
            if HL[i] is None:
                if i:
                    open_left(i - 1)
                else:
                    HL[0] = np.zeros((d * d, d * d))
            if HR[i] is None:
                if i < N - 2:
                    open_right(i + 1)
                else:
                    HR[i] = np.zeros((d * d, d * d))
            v = psi.transpose(1, 0, 2, 3).ravel()                         # a, s, t, b
            if avoid is not None:
                z = np.einsum("ae,sec,tcf,bf->astb", OL[i], avoid[i], avoid[i + 1], OR[i + 1], optimize=True).ravel()
            f = lambda v: (0 if avoid is None else -5 * z * (z @ v)) - ((HL[i] @ v.reshape(-1, b)).ravel() + (v.reshape(a, -1) @ HR[i]).ravel())
            E, v = F.lanczos(f, v, ncv)
            U, S, V, e = F.split(v.reshape(a, d, d, b).transpose(1, 0, 2, 3), c, 1e-17)
            S = S / np.linalg.norm(S)
            lost = max(lost, e)
            if way:
                A[i], A[i + 1] = U, S[None, :, None] * V
                if avoid is not None:
                    OL[i + 1] = np.einsum("ae,sab,sef->bf", OL[i], U, avoid[i], optimize=True)
                HR[i] = None
                if i < N - 2:
                    left(i)
            else:
                A[i], A[i + 1] = U * S, V
                if avoid is not None:
                    OR[i] = np.einsum("sab,bc,sdc->ad", V, OR[i + 1], avoid[i + 1], optimize=True)
                HL[i] = None
                if i > 0:
                    right(i)
        es.append(-E)
        if last is not None and c == chi and abs(E - last) < tol:
            break
        last = E
    return A, -E, lost


def ratio(st, A):
    N = len(A)
    o = st.O["y"] if "y" in st.O else st.O["s"]
    A, _ = F.right_canonical(A)

    def corr(i, j):
        B = list(A)
        for k in (i, j):
            B[k] = B[k] * ((-1) ** k * o)[:, None, None]
        return F.overlap(A, B)
    return corr(N // 4, 3 * N // 4) / corr(3 * N // 8, 5 * N // 8)


def start(st, N, chi):
    """The leading state of T: close to the lowest state of the cut H."""
    return F.ground(st, N, chi, sweeps=8, tol=1e-5)[0]


def cut3(J, N, chi, model=None, first="T"):
    """H cut at three columns without a lapse: energy and the ratio of correlations that fixes its critical coupling.
    first: start from the state of T, or from a nearly uniform product state ("flat"); the lower energy counts."""
    st = F.Ising(J) if model == "ising" else F.Strip(J, 2)
    A, E, lost = chain(terms(pieces(st), N, lambda x: 1.), N, st.d, chi, A=start(st, N, chi) if first == "T" else None, tol=1e-9, ncv=4 if first == "T" else 6)
    return {"E": E, "ratio": abs(ratio(st, A)), "lost": lost}


def speed(J, chi, Ns=(32, 64), model=None):
    """Speed of the critical cut H: the lowest state that the order operator reaches (odd) lies pi v / 2 (N + b) above the
    ground state of an Ising-critical chain with free ends; v and b from two lengths."""
    st = F.Ising(J) if model == "ising" else F.Strip(J, 2)
    phi, name, gaps = pieces(st), "s" if model == "ising" else "y", []
    for N in Ns:
        T = terms(phi, N, lambda x: 1.)
        A, E0, _ = chain(T, N, st.d, chi, A=start(st, N, chi), tol=1e-9, ncv=4)
        B, _ = F.put(st, A, N // 2, name)
        B, E1, _ = chain(T, N, st.d, chi, A=B, tol=1e-9, ncv=4, avoid=A)
        gaps.append([N, E1 - E0, abs(F.overlap(A, B))])
    (n, a, _), (m, b, _) = gaps
    return {"gaps": gaps, "v": 2 / np.pi * (m - n) / (1 / b - 1 / a)}


def anomaly(N, q, amp, cv=.5):
    """E(+) + E(-) - 2 E(0) of a critical chain with speed 1 and free ends, from the conformal anomaly:
    E = -(c/24 pi) int N'^2/N - pi c / (24 int 1/N)."""
    x = np.linspace(0, N - 1, 20001)
    out = np.pi * cv / 12 / (N - 1)
    for s in (1, -1):
        n, dn = 1 + s * amp * np.cos(q * x), -s * amp * q * np.sin(q * x)
        m = lambda f: (f[1:] + f[:-1]).sum() / 2 * (x[1] - x[0])
        out += -cv / 24 / np.pi * m(dn ** 2 / n) - np.pi * cv / 24 / m(1 / n)
    return out


def answer(J, N, chi, waves, amp=.2, model=None):
    """Second order in the lapse 1 + amp cos(2 pi n x / (N - 1)): R(q) = 4 (E(+) + E(-) - 2 E(0)) / (2 amp^2 N)."""
    st = F.Ising(J) if model == "ising" else F.Strip(J, 2)
    phi = pieces(st)
    A0, E0, lost = chain(terms(phi, N, lambda x: 1.), N, st.d, chi, A=start(st, N, chi), tol=1e-10, ncv=4)
    rows = []
    for n in waves:
        q = 2 * np.pi * n / (N - 1)
        E = []
        for s in (1, -1):
            _, e, x = chain(terms(phi, N, lambda x: 1 + s * amp * np.cos(q * x)), N, st.d, chi, A=A0, tol=1e-10, ncv=4)
            E.append(e)
        rows.append({"n": n, "q": q, "E": E, "R": 2 * (E[0] + E[1] - 2 * E0) / (amp ** 2 * (N - 1)), "unit": anomaly(N, q, amp)})
    return {"E0": E0, "lost": lost, "rows": rows}


# --- free fall -----------------------------------------------------------------------------------------------------------
def fall(J, N, chi, tmax=16, model=None):
    """Correlations <O_x T^t O_0> in the middle of a chain, for even and odd operators, at every distance x."""
    st = F.Ising(J) if model == "ising" else F.Strip(J, 2)
    A, e, lost = F.ground(st, N, chi, sweeps=16, tol=1e-9)
    A, _ = F.right_canonical(A)
    _, lam, _ = F.step(st, A, chi)
    if model == "ising":
        ops = {"s": st.O["s"]}
    else:
        import itertools
        S = list(itertools.product(range(3), repeat=2))
        pick = lambda a, g: np.array([(s[0] == a) + g * (s[1] == a) for s in S], float)
        ops = {"y-": pick(1, -1), "xt-": pick(0, -1) - pick(2, -1), "y+": pick(1, 1), "xt+": pick(0, 1) - pick(2, 1)}
    out = {}
    c = N // 2

    def profile(B, o):                                                   # <0| O_x |B> for all x
        L, R = [np.eye(1)], [np.eye(1)]
        for a, b in zip(A, B):
            L.append(np.einsum("ab,sac,sbd->cd", L[-1], a, b, optimize=True))
        for a, b in zip(reversed(A), reversed(B)):
            R.append(np.einsum("sab,bc,sdc->ad", a, R[-1], b, optimize=True))
        R = R[::-1]
        return np.array([np.einsum("ab,sac,s,sbd,cd->", L[i], A[i], o, B[i], R[i + 1], optimize=True) for i in range(N)])
    for name, o in ops.items():
        m = profile(A, o)
        B = list(A)
        B[c] = B[c] * (o - m[c])[:, None, None]
        B, ln = F.right_canonical(B)
        C = []
        for t in range(tmax + 1):
            C.append((np.exp(ln) * (profile(B, o) - m * F.overlap(A, B))).tolist())
            if t < tmax:
                B, x, _ = F.step(st, B, chi)
                ln += x - lam
        out[name] = C
    return {"S_bits": e, "lost": lost, "C": out}


def read_fall(r, name, base=np.pi, d=.1, t=None):
    """Energy at rest and eps eps'' at rest of the lightest state that an operator reaches at momentum base, from C(x, t).
    eps(q, t) = -1/2 ln C(q, t + 2) / C(q, t); eps^2 is even in q and is fitted through q = 0, d, 2 d, 3 d.  -> list over t.
    d below about 0.1 to 0.15 meets the end of the chain (Ising, N = 64: 0.99 at d = 0.15, 0.95 at 0.1)."""
    C = np.array(r["C"][name])
    x = np.arange(C.shape[1]) - C.shape[1] // 2

    def eps(q, t):
        f = [(C[u] * np.cos(q * x)).sum() for u in (t, t + 2)]
        return -.5 * np.log(f[1] / f[0]) if f[1] / f[0] > 0 else np.nan
    out = []
    for t in range(4, len(C) - 2, 2) if t is None else (t,):
        e = eps(base, t)
        y = [(eps(base + k * d, t) ** 2 - e * e) / (k * d) ** 2 for k in (1, 2, 3)]
        out.append((t, e, 1.5 * y[0] - .6 * y[1] + .1 * y[2]))
    return out


KC = F.KC
RUNS = {"local": ("local", [(KC, 64, 40, 8, "ising"), (2.547, 32, 48, 4)]),
        "row": ("local", [(J, 32, 32, 8, "row") for J in (1.5, 2.547, 5.)]),
        "layers": ("layers", [(KC, 128, 40, (4, 8, 16, 24, 32), "ising"), (2.547, 128, 64)]),
        "fall": ("fall", [(.38, 64, 32, 16, "ising"), (1.5, 48, 40), (1.75, 64, 48)]),
        "near": ("fall", [(2., 96, 56, 20), (2.25, 128, 64, 24)]),
        "elastic": ("answer", [(.439339, 128, 32, (2, 4, 8, 16), .2, "ising"), (.439339, 64, 32, (2, 4, 8), .4, "ising"), (.4, 128, 32, (2, 4, 8, 16), .2, "ising")]),
        "cut3": ("cut3", [(KC, 64, 32, "ising"), (.99 * KC, 64, 32, "ising"), (2.547, 64, 32), (2.45, 64, 32)])}


def work(job):
    t = time.time()
    f, a = job
    return dict(globals()[f](*a), job=[f, list(a)], sec=round(time.time() - t))


def many(name, jobs=None, cores=2):
    import multiprocessing as mp
    path = os.path.join(HERE, "results_lapse.json")
    f, todo = RUNS[name] if jobs is None else jobs
    D = json.load(open(path)) if os.path.exists(path) else {}
    done = [x["job"][1] for x in D.get(name, [])]
    todo = [(f, a) for a in todo if json.loads(json.dumps(a)) not in done]
    with mp.get_context("fork").Pool(cores) as pool:
        for r in pool.imap_unordered(work, todo):
            D = json.load(open(path)) if os.path.exists(path) else {}
            D.setdefault(name, []).append(json.loads(json.dumps(r)))
            json.dump(D, open(path, "w"))
            yield r


# --- tests -----------------------------------------------------------------------------------------------------------------
def test_clusters():
    """The clusters add up to H, and the three-column chain finds the lowest state of their sum, with and without a lapse."""
    st = F.Ising(.4)
    phi = clusters(st, 5)
    h = np.zeros((32, 32))
    for l, p in phi.items():
        for a in range(5 - l + 1):
            h += np.kron(np.kron(np.eye(2 ** a), p), np.eye(2 ** (5 - l - a)))
    assert abs(h - log_step(st, 5)).max() < 1e-10
    for st, N in ((F.Ising(.4), 8), (F.Strip(1.3, 2), 4)):
        d, phi = st.d, clusters(st, 3)
        lap = lambda x: 1 + .3 * np.cos(x)
        H = np.zeros((d ** N, d ** N))
        for l, p in phi.items():
            for a in range(N - l + 1):
                H += lap(a + (l - 1) / 2) * np.kron(np.kron(np.eye(d ** a), p), np.eye(d ** (N - l - a)))
        A, E, _ = chain(terms(phi, N, lap), N, d, 81, tol=1e-12, sweeps=30)
        w = np.linalg.eigvalsh(H)[0]
        assert abs(E - w) < 1e-7, (E, w)


def test_layers():
    """A partial step against the full matrix."""
    st, N = F.Strip(1.3, 2), 4
    A, _, _ = F.ground(st, N, 81)
    A, _ = F.right_canonical(A)
    P = Part(st, N, 1, 3, "layer")
    B, a, _ = apply(P, A, 81)
    X = np.kron(np.kron(np.eye(9), F.dense(st, 2)), np.eye(9)) @ F.full(A)
    assert abs(np.log(np.linalg.norm(X)) - a) < 1e-9 and abs(F.full(B) @ X / np.linalg.norm(X) - 1) < 1e-9


def test_fall():
    """The Ising chain above its critical temperature: cosh eps = cosh m + 1 - cos q, so eps eps'' at rest is m / sinh m."""
    r = fall(.38, 64, 32, 12, "ising")
    m = np.arccosh(np.cosh(.76) / np.tanh(.76) - 1)
    _, e, a = read_fall(r, "s", base=0, d=.15, t=8)[0]
    assert abs(e - m) < 2e-3 and abs(a - m / np.sinh(m)) < 5e-3, (e, m, a, m / np.sinh(m))


def test_anomaly():
    """The critical Ising chain answers a lapse with the conformal anomaly, c = 1/2, at its own speed."""
    K = .439339                                                          # critical coupling of H cut at three columns
    v = speed(K, 24, (32, 64), "ising")["v"]
    r = answer(K, 64, 24, (4,), .4, "ising")
    a = (sum(r["rows"][0]["E"]) - 2 * r["E0"]) / r["rows"][0]["unit"] / v
    assert abs(a - 1) < .02, a


if __name__ == "__main__":
    if "--tests" in sys.argv:
        for name, f in list(globals().items()):
            if name.startswith("test_"):
                f()
                print("ok  ", name)
    elif "--run" in sys.argv:
        for r in many(sys.argv[sys.argv.index("--run") + 1]):
            print(r["job"], r["sec"], "s", flush=True)
