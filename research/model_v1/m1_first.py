"""
m1_first.py -- model_v1, stage S8: the first law for the directors, on strips.

A strip of directors, W cubes wide and N columns long, with the third axis as time.  Directors: 0 = along x (the chain),
1 = along y (across the strip), 2 = along time.  Equal neighbours along axis a cost J unless both are a.  The step of time
T = w^(1/2) (x) M w^(1/2) is symmetric; T^2 = exp(-2H).  Its leading state |0> is found as a matrix product state (two-site
DMRG on T itself).  A packet is phi = T^tau O |0>, O the order operator on one column.  Energy of phi: -d ln|phi|^2 / d(2 tau).

Entropy of half the chain in (1 - eps) |0><0| + eps |phi><phi|: exact from the two matrix product states, in the space
spanned by their Schmidt vectors.

  python3 research/model_v1/m1_first.py rings       exact levels on rings: where a strip is critical
  python3 research/model_v1/m1_first.py --run NAME  a set of RUNS (ising, share, conv, long, jc, jc2, jc3); resumes
  python3 research/model_v1/m1_first.py --tests
Results in results_first.json.
"""
import itertools
import json
import os
import sys

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

HERE = os.path.dirname(os.path.abspath(__file__))


def bond(J, a):
    B = np.ones((3, 3))
    for s in range(3):
        if s != a:
            B[s, s] = np.exp(-J)
    return B


class Strip:
    """Tables of one column: R[s, t] square root of the weight between columns, r[s] of the weight inside, M[s', s] in time.
    close = 0: open strip; 1: a tube (for W = 2 the closing bond doubles the one that is there)."""

    def __init__(self, J, W, close=0):
        self.J, self.W, self.close = J, W, close
        S = list(itertools.product(range(3), repeat=W))
        d = self.d = len(S)
        Bx, By, M = (bond(J, a) for a in range(3))
        self.R = np.array([[np.prod([Bx[s[y], t[y]] for y in range(W)]) for t in S] for s in S]) ** .5
        ring = [(y, y + 1) for y in range(W - 1)] + ([(W - 1, 0)] if close and W > 1 else [])
        self.r = np.array([np.prod([By[s[i], s[j]] for i, j in ring]) for s in S]) ** .5
        self.M = self.r[:, None] * np.array([[np.prod([M[s[y], t[y]] for y in range(W)]) for t in S] for s in S]) * self.r
        # order operators: staggered across the strip; "xt": director along x minus along time; "y": along y against the rest
        sg = [(-1) ** y for y in range(W)]
        self.O = {"xt": np.array([sum(sg[y] * ((s[y] == 0) - (s[y] == 2)) for y in range(W)) for s in S], float),
                  "y": np.array([sum(sg[y] * (3 * (s[y] == 1) - 1) for y in range(W)) for s in S], float)}


class Ising:
    """Reference: the square-lattice Ising model at coupling K, in the same form.  Critical at K = ln(1 + 2^(1/2)) / 2."""

    def __init__(self, K):
        self.d = 2
        self.R = np.exp(K * np.array([[1, -1], [-1, 1.]]) / 2)
        self.M = np.exp(K * np.array([[1, -1], [-1, 1.]]))
        self.O = {"s": np.array([1., -1.])}


# --- exact levels on rings ----------------------------------------------------------------------------------------------
def levels(J, L, W, close=0, k=4, tol=1e-8):
    """Leading eigenvalues of T on a ring of L columns."""
    st = Strip(J, W, close)
    d, N = st.d, st.d ** L
    r = np.zeros((d,) * L)
    for x in range(L):
        y = (x + 1) % L
        s = [1] * L
        s[x] = s[y] = d
        r = r + np.log(st.R if x < y else st.R.T).reshape(s)
    r = np.exp(r).ravel()

    def mv(v):
        v = r * v.ravel()
        for _ in range(L):
            v = (st.M @ v.reshape(d, -1)).T.ravel()
        return r * v
    w = eigsh(LinearOperator((N, N), matvec=mv, dtype=float), k=k, which="LM", tol=tol, return_eigenvectors=False)
    return w[np.argsort(-abs(w))]


# --- matrix product states ------------------------------------------------------------------------------------------------
# A site tensor is A[s, a, b].  An environment L[s', s, a', a] of a site holds all columns to its left, with the weights to it.
def grow(E, B, A, R, M):
    """Environment of the next site: E that of this one, B (bra) and A (ket) this site's tensors.  For the right side pass
    tensors with the bonds exchanged and R transposed."""
    Z = B.conj().transpose(0, 2, 1)[:, None] @ ((M[:, :, None, None] * E) @ A[None])      # bra spin, ket spin, a', a
    d, a, b = len(M), B.shape[2], A.shape[2]
    Z = (R.T @ Z.reshape(d, -1)).reshape(d, d, -1).transpose(1, 0, 2)                     # bra weight to the next column
    return (R.T @ Z.reshape(d, -1)).reshape(d, d, a, b).transpose(1, 0, 2, 3)


def edge(d):
    return np.ones((d, d, 1, 1))


def turn(A):
    return A.transpose(0, 2, 1)


def two(EL, ER, psi, R, M):
    """T on two sites, psi[s, a, t, b]; EL, ER from wrap."""
    d, a, _, b = psi.shape
    psi = (psi * R[:, None, :, None]).reshape(d * a, d * b)
    return (EL @ psi @ ER.T).reshape(d, EL.shape[0] // d, d, -1) * R[:, None, :, None]


def wrap(E, M):
    """Environment with the step in time of its site, as one matrix."""
    d = len(M)
    return (M[:, :, None, None] * E).transpose(0, 2, 1, 3).reshape(d * E.shape[2], d * E.shape[3])


def split(psi, chi, cut, rng=np.random.default_rng(1)):
    """Singular values of two sites, the chi largest.  Large blocks: from a random sketch with two rounds of power iteration."""
    d, a, _, b = psi.shape
    if min(d * a, d * b) > 2 * (chi + 30):
        m = psi.reshape(d * a, d * b)
        q = np.linalg.qr(m @ rng.standard_normal((d * b, chi + 30)))[0]
        for _ in range(2):
            q = np.linalg.qr(m @ np.linalg.qr(m.T @ q)[0])[0]
        p, c = np.linalg.qr((q.T @ m).T)
        U, S, V = np.linalg.svd(c.T)
        U, V = q @ U, (p @ V.T).T
        n2 = (m * m).sum()
        w = S ** 2 / n2
        k = max(1, min(chi, int((w > cut).sum())))
        return U[:, :k].reshape(d, a, k), S[:k], V[:k].reshape(k, d, b).transpose(1, 0, 2), max(0., 1 - w[:k].sum())
    try:
        U, S, V = np.linalg.svd(psi.reshape(d * a, d * b), full_matrices=False)
    except np.linalg.LinAlgError:
        import scipy.linalg
        U, S, V = scipy.linalg.svd(psi.reshape(d * a, d * b), full_matrices=False, lapack_driver="gesvd")
    w = (S / np.linalg.norm(S)) ** 2
    k = max(1, min(chi, int((w > cut).sum())))
    return U[:, :k].reshape(d, a, k), S[:k], V[:k].reshape(k, d, b).transpose(1, 0, 2), w[k:].sum()


def ground(st, N, chi, sweeps=12, cut=1e-17, tol=1e-10, seed=0, log=False):
    """Leading state of T -> right-canonical tensors with the centre on site 0, ln of the eigenvalue, lost weight."""
    d = st.d
    rng = np.random.default_rng(seed)
    A = [np.ones((d, 1, 1)) * (1 + .1 * rng.random((d, 1, 1))) for _ in range(N)]
    A = [a / np.linalg.norm(a) for a in A]
    RE, LE = [None] * N, [None] * N
    LE[0], RE[N - 1] = edge(d), edge(d)
    nr = np.zeros(N)
    for i in range(N - 1, 0, -1):
        E = grow(RE[i], turn(A[i]), turn(A[i]), st.R.T, st.M)
        RE[i - 1] = E / abs(E).max()
    last, c = None, chi
    for sw in range(sweeps):
        c = min(chi, 16 * 2 ** sw)
        lost = 0
        for i, way in [(i, 1) for i in range(N - 1)] + [(i, 0) for i in range(N - 2, -1, -1)]:
            psi = np.einsum("sac,tcb->satb", A[i], A[i + 1], optimize=True)
            sh = psi.shape
            EL, ER = wrap(LE[i], st.M), wrap(RE[i + 1], st.M)
            f = lambda v: two(EL, ER, v.reshape(sh), st.R, st.M).ravel()
            n = psi.size
            if n < 30:
                T = np.array([f(e) for e in np.eye(n)])
                w, v = np.linalg.eigh((T + T.T) / 2)
                lam, v = w[-1], v[:, -1]
            else:
                lam, v = lanczos(f, psi.ravel(), 4)
            U, S, V, e = split(v.reshape(sh), c, cut)
            lost = max(lost, e)
            S = S / np.linalg.norm(S)
            if way:
                A[i], A[i + 1] = U, S[None, :, None] * V
                E = grow(LE[i], U, U, st.R, st.M)
                nr[i] = np.log(abs(E).max())
                LE[i + 1] = E / abs(E).max()
            else:
                A[i], A[i + 1] = U * S, V
                E = grow(RE[i + 1], turn(V), turn(V), st.R.T, st.M)
                RE[i] = E / abs(E).max()
            if i == N // 2 - 1:
                ent = -(S ** 2 * np.log2(S ** 2 + 1e-300)).sum()
        if log:
            print(f"    sweep {sw}: chi {c}, entropy {ent:.10f} bits, lost {lost:.1e}", flush=True)
        if last is not None and c == chi and abs(ent - last) < tol:
            break
        last = ent
    return A, ent, lost


def lanczos(f, v, k):
    """Largest eigenvalue of a symmetric map, k steps from v."""
    v = v / np.linalg.norm(v)
    Q, al, be = [v], [], []
    for j in range(k):
        w = f(Q[j])
        al.append(w @ Q[j])
        for _ in range(2):
            for q in Q:
                w = w - (w @ q) * q
        b = np.linalg.norm(w)
        if b < 1e-13 * abs(al[0]) or j == k - 1:
            break
        be.append(b)
        Q.append(w / b)
    e, u = np.linalg.eigh(np.diag(al) + np.diag(be[:len(al) - 1], 1) + np.diag(be[:len(al) - 1], -1))
    x = sum(c * q for c, q in zip(u[:, -1], Q))
    return e[-1], x / np.linalg.norm(x)


def right_canonical(A):
    """Centre on site 0; -> tensors (first one normalised), ln of the norm."""
    A = list(A)
    ln = 0.
    for i in range(len(A) - 1, 0, -1):
        d, a, b = A[i].shape
        q, r = np.linalg.qr(A[i].transpose(0, 2, 1).reshape(d * b, a))
        A[i] = q.reshape(d, b, -1).transpose(0, 2, 1)
        A[i - 1] = A[i - 1] @ r.T
        n = np.linalg.norm(A[i - 1])
        A[i - 1] = A[i - 1] / n
        ln += np.log(n)
    return A, ln


def step(st, A, chi, cut=1e-18, sweeps=1, guess=None):
    """T applied to a state (right-canonical, centre on site 0), fitted by a state of bond chi with two-site sweeps.
    -> new state (right-canonical, normalised), ln of the norm of T A, lost weight."""
    N, d = len(A), st.d
    B = list(guess if guess is not None else A)
    RE, LE, rn, ln = [None] * N, [None] * N, np.zeros(N), np.zeros(N)
    LE[0], RE[N - 1] = edge(d), edge(d)
    for i in range(N - 1, 0, -1):
        E = grow(RE[i], turn(B[i]), turn(A[i]), st.R.T, st.M)
        m = abs(E).max()
        RE[i - 1], rn[i - 1] = E / m, rn[i] + np.log(m)
    for _ in range(sweeps):
        lost = 0
        # the ket's own centre does not matter: A is used as it is
        for i, way in [(i, 1) for i in range(N - 1)] + [(i, 0) for i in range(N - 2, -1, -1)]:
            psi = two(wrap(LE[i], st.M), wrap(RE[i + 1], st.M), np.einsum("sac,tcb->satb", A[i], A[i + 1], optimize=True), st.R, st.M)
            U, S, V, e = split(psi, chi, cut)
            lost = max(lost, e)
            if way:
                B[i] = U
                B[i + 1] = S[None, :, None] * V
                E = grow(LE[i], U, A[i], st.R, st.M)
                m = abs(E).max()
                LE[i + 1], ln[i + 1] = E / m, ln[i] + np.log(m)
            else:
                B[i], B[i + 1] = U * S, V
                E = grow(RE[i + 1], turn(V), turn(A[i + 1]), st.R.T, st.M)
                m = abs(E).max()
                RE[i], rn[i] = E / m, rn[i + 1] + np.log(m)
    n = np.linalg.norm(B[0])
    B[0] = B[0] / n
    return B, np.log(n) + ln[0] + rn[1], lost


def halves(A, cut):
    """Schmidt form at a bond of a right-canonical state with centre 0: -> values S, left-canonical left part whose last
    bond is the Schmidt basis, and the rotation of the right part's first bond."""
    X = [None] * cut
    c = np.eye(1)
    for i in range(cut):
        m = np.einsum("ca,sab->scb", c, A[i], optimize=True)
        d, a, b = m.shape
        q, c = np.linalg.qr(m.reshape(d * a, b))
        X[i] = q.reshape(d, a, -1)
    U, S, V = np.linalg.svd(c, full_matrices=False)
    return S, V


def mixed(A0, A1, eps, cut):
    """Entropy (nats) of the right part, columns cut..N-1, in (1 - eps) |0><0| + eps |1><1|, minus that in |0>; also
    -tr (rho_1 - rho_0) ln rho_0 inside the support of rho_0, the weight of rho_1 outside it, and S(rho_1) - S(rho_0)."""
    N = len(A0)
    S0, V0 = halves(A0, cut)
    S1, V1 = halves(A1, cut)
    G = np.eye(1)                                                        # overlap of the right parts, <0| |1>
    for i in range(N - 1, cut - 1, -1):
        G = np.einsum("sab,bc,sdc->ad", A0[i], G, A1[i], optimize=True)
    G = V0 @ G @ V1.T
    P = np.eye(G.shape[1]) - G.T @ G
    w, u = np.linalg.eigh((P + P.T) / 2)
    Q = np.sqrt(np.clip(w, 0, None))[:, None] * u.T
    F = np.vstack([G, Q]) * S1                                           # Schmidt vectors of |1> in the joint basis
    k = len(S0)
    r1 = F @ F.T
    r0 = np.diag(np.concatenate([S0 ** 2, np.zeros(Q.shape[0])]))

    def ent(r):
        e = np.linalg.eigvalsh(r)
        e = e[e > 1e-16]
        return -(e * np.log(e)).sum()
    s0 = -(S0 ** 2 * np.log(S0 ** 2)).sum()
    K = -((np.diag(r1)[:k] - S0 ** 2) * np.log(S0 ** 2)).sum()
    out = {"dS": {str(e): ent((1 - e) * r0 + e * r1) - s0 for e in eps}, "K": K, "outside": float(np.trace(r1[k:, k:])), "dS_pure": ent(r1) - s0}
    return out


def overlap(A, B):
    G = np.eye(1)
    for a, b in zip(reversed(A), reversed(B)):
        G = np.einsum("sab,bc,sdc->ad", a, G, b, optimize=True)
    return float(G[0, 0])


def put(st, A, i, name):
    """O on column i, staggered along the chain; -> state (centre 0, normalised), ln norm"""
    B = list(A)
    B[i] = B[i] * ((-1) ** i * st.O[name])[:, None, None]
    return right_canonical(B)


def weight_half(x, tau):
    """First-law value over energy, for the energy density of a packet made by a scaling operator at distance x and time
    tau before the cut: 2 pi int_0^inf y g(y) dy, g = (2/pi) tau^3 / ((y - x)^2 + tau^2)^2."""
    y = np.linspace(0, x + 400 * tau, 2000001)
    g = 2 / np.pi * tau ** 3 / ((y - x) ** 2 + tau ** 2) ** 2
    return 2 * np.pi * float(((y * g)[1:] + (y * g)[:-1]).sum() / 2 * (y[1] - y[0]))


# --- runs ---------------------------------------------------------------------------------------------------------------------
EPS = (1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7)


def critical(J, N, chi, W=2, close=0):
    """Entropy of half an open chain and correlations of the order operator at distances N/2 and N/4 about the middle."""
    st = Strip(J, W, close)
    A, e, l = ground(st, N, chi, sweeps=16, tol=1e-7)
    A, _ = right_canonical(A)

    def corr(i, j, o):
        B = list(A)
        for k in (i, j):
            B[k] = B[k] * ((-1) ** k * st.O[o])[:, None, None]
        return overlap(A, B)
    out = {"S_bits": e, "lost": l}
    for o in st.O:
        out[o] = [corr(N // 4, 3 * N // 4, o), corr(3 * N // 8, 5 * N // 8, o)]
    return out


def packets(J, N, chi, plan=((4, 2), (8, 4), (16, 8), (32, 16)), op="y", W=2, close=0, model=None):
    """plan: (k, tau); the packet sits k + 1/2 columns to the right of the cut in the middle."""
    st = Ising(J) if model == "ising" else Strip(J, W, close)
    A, e, l = ground(st, N, chi, sweeps=24, tol=1e-9)
    A, _ = right_canonical(A)
    _, lam, _ = step(st, A, chi)
    rows = []
    for k, tau in plan:
        B, l0 = put(st, A, N // 2 + k, op)
        ln, keep, lost = [2 * l0], None, 0
        for m in range(1, tau + 2):
            B, x, y = step(st, B, chi)
            ln.append(ln[-1] + 2 * (x - lam))
            lost = max(lost, y)
            if m == tau:
                keep = B
        dim = -.5 * (ln[tau + 1] - ln[tau - 1]) / np.log((tau + 1) / (tau - 1))
        x = k + .5
        r = {"x": x, "tau": tau, "E": dim / tau, "dim": dim, "law": dim / tau * weight_half(x, tau), "law_point": 2 * np.pi * x * dim / tau,
             "mean": overlap(A, keep), "lost": lost, "ln_norm": ln}
        r.update(mixed(A, keep, EPS, N // 2))
        r["share"] = {a: b / float(a) / r["law"] for a, b in r["dS"].items()}
        r["share_K"] = {a: b / float(a) / r["K"] for a, b in r["dS"].items()}
        rows.append(r)
    return {"S_bits": e, "lost": l, "ln_lambda": lam, "rows": rows}


WIDE, NARROW = ((4, 2), (8, 4), (16, 8), (32, 16)), ((8, 2), (16, 2), (32, 2))
KC = float(np.log(1 + 2 ** .5) / 2)
RUNS = {"jc": ("critical", [(J, N, 32) for N in (32, 64, 128) for J in (2.5, 2.6, 2.7, 2.8)]),
        "jc2": ("critical", [(J, N, 40) for N in (64, 128, 256) for J in (2.55, 2.565, 2.58)]),
        "jc3": ("critical", [(J, N, 80) for N in (64, 128) for J in (2.55, 2.565)]),
        "ising": ("packets", [(KC, 128, 40, WIDE + NARROW, "s", 1, 0, "ising"), (KC, 256, 48, WIDE, "s", 1, 0, "ising"), (.4, 128, 32, WIDE, "s", 1, 0, "ising")]),
        "share": ("packets", [(2.547, 128, 48, WIDE + NARROW), (2., 128, 48, WIDE), (2.547, 128, 80, WIDE)]),
        "conv": ("packets", [(2.55, 64, chi, WIDE[:2]) for chi in (48, 80, 128)]),
        "long": ("packets", [(2.547, 256, 48, WIDE), (2.547, 256, 64, WIDE), (2.547, 256, 96, WIDE)])}


def work(job):
    import time
    t = time.time()
    f, a = job
    return dict(globals()[f](*a), job=[f, list(a)], sec=round(time.time() - t))


def many(name, jobs=None, cores=2):
    """Runs the jobs that are not yet in results_first.json and saves each as it ends."""
    import multiprocessing as mp
    path = os.path.join(HERE, "results_first.json")
    f, todo = RUNS[name] if jobs is None else jobs
    D = json.load(open(path)) if os.path.exists(path) else {}
    done = [x["job"][1] for x in D.get(name, [])]
    todo = [(f, a) for a in todo if json.loads(json.dumps(a)) not in done]
    with mp.get_context("fork").Pool(cores) as pool:
        for r in pool.imap_unordered(work, todo):
            D = json.load(open(path)) if os.path.exists(path) else {}
            D.setdefault(name, []).append(json.loads(json.dumps(r)))
            json.dump(D, open(path, "w"), indent=0)
            yield r


# --- tests ------------------------------------------------------------------------------------------------------------------
def dense(st, N):
    d = st.d
    T = np.ones((1, 1))
    for _ in range(N):
        T = np.kron(T, st.M)
    S = np.array(list(itertools.product(range(d), repeat=N)))
    w = np.ones(len(S))
    for i in range(N - 1):
        w = w * st.R[S[:, i], S[:, i + 1]]
    return w[:, None] * T * w


def full(A):
    v = np.ones((1, 1))
    for a in A:
        v = np.einsum("xa,sab->xsb", v, a).reshape(-1, a.shape[2])
    return v[:, 0]


def test_dense():
    """State, packet, norm and mixed entropy against full matrices."""
    for W, N, J in ((1, 6, 1.1), (2, 4, 2.)):
        st = Strip(J, W)
        T = dense(st, N)
        assert abs(T - T.T).max() < 1e-12
        w, v = np.linalg.eigh(T)
        g = v[:, -1]
        A, _, _ = ground(st, N, 90, tol=1e-13)
        A, _ = right_canonical(A)
        assert abs(abs(full(A) @ g) - 1) < 1e-10, full(A) @ g
        g = full(A)
        B, l0 = put(st, A, N - 2, "xt")
        o = (-1) ** (N - 2) * st.O["xt"]
        p = (g.reshape(st.d ** (N - 2), st.d, -1) * o[None, :, None]).ravel()
        assert abs(np.log(np.linalg.norm(p)) - l0) < 1e-9
        p /= np.linalg.norm(p)
        for _ in range(2):
            B, l, _ = step(st, B, 90)
            p = T @ p
            assert abs(np.log(np.linalg.norm(p)) - l) < 1e-9, (l, np.log(np.linalg.norm(p)))
            p /= np.linalg.norm(p)
            assert abs(full(B) @ p - 1) < 1e-9
        c = N // 2
        m = mixed(A, B, (1e-2, 1e-5), c)
        sh = (st.d ** c, -1)
        r0, r1 = (x.reshape(sh).T @ x.reshape(sh) for x in (g, p))

        def ent(r):
            e = np.linalg.eigvalsh(r)
            e = e[e > 1e-16]
            return -(e * np.log(e)).sum()
        for e in (1e-2, 1e-5):
            x = ent((1 - e) * r0 + e * r1) - ent(r0)
            assert abs(x - m["dS"][str(e)]) < 1e-9, (x, m)
        assert abs(ent(r1) - ent(r0) - m["dS_pure"]) < 1e-7


def test_sketch():
    """The sketched truncation against the full one, on values that fall over ten orders."""
    rng = np.random.default_rng(3)
    q, p = (np.linalg.qr(rng.standard_normal((270, 270)))[0] for _ in range(2))
    S = 10 ** (-np.arange(270) / 18)
    psi = (q * S @ p).reshape(9, 30, 9, 30)
    U, s, V, _ = split(psi, 40, 0)
    assert abs(s / S[:40] - 1).max() < 1e-9
    assert abs(np.einsum("sac,c,tcb->satb", U, s, V) - ((q[:, :40] * S[:40]) @ p[:40]).reshape(psi.shape)).max() < 1e-9


def test_weight():
    assert abs(weight_half(10, .05) / (2 * np.pi * 10) - 1) < 1e-3


if __name__ == "__main__":
    if "--tests" in sys.argv:
        for name, f in list(globals().items()):
            if name.startswith("test_"):
                f()
                print("ok  ", name)
    elif "--run" in sys.argv:
        for r in many(sys.argv[sys.argv.index("--run") + 1]):
            print(r["job"], r["sec"], "s", flush=True)
    elif "rings" in sys.argv:
        for J in (1.5, 2, 2.25, 2.5, 2.75, 3, 4):
            for L in (4, 6):
                w = levels(J, L, 2)
                print(f"J {J} L {L}:", " ".join(f"{-np.log(abs(x / w[0])) * L / 2 / np.pi:.4f}{'-' if x < 0 else '+'}" for x in w[1:]))
