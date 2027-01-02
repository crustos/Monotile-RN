"""The figures of fluctuating_lapse.tex that are new in model_v2: counting, closed, source.  chair, critical, layers and towers are copies from model_v1/paper.
python3 make_figures.py [--png]  (needs matplotlib; closed reads ../cache/crit_*.npz)"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
load = lambda n: json.load(open(os.path.join(HERE, "..", n)))
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "pdf.fonttype": 42, "axes.titlelocation": "left",
                     "savefig.bbox": "tight", "lines.linewidth": 1.2})
BLUE, ORANGE, GREY = "#1F5A8C", "#C8590A", "#6B6B6B"
W = 6.2


def panels(h=2.6, **k):
    fig, ax = plt.subplots(1, 2, figsize=(W, h), layout="constrained", **k)
    for a, l in zip(ax, "ab"):
        a.text(-0.17, 1.04, l, transform=a.transAxes, fontweight="bold", fontsize=10)
    return fig, ax


def save(fig, name):
    fig.savefig(os.path.join(HERE, "figures", name + ".pdf"))
    if "--png" in sys.argv:
        fig.savefig("/tmp/" + name + ".png", dpi=170)
    return fig


def counting():
    """T1 and T1b: stiffness without directors against 1 / (n h), free and closed sides."""
    fig, ax = panels(sharey=True)
    st = {1: (GREY, "^", ":"), 2: (ORANGE, "o", "-"), 3: (BLUE, "s", "--")}
    for a, f, k0, t in ((ax[0], "results_counting.json", 3 / 8, "free sides"), (ax[1], "results_counting_closed.json", 5 ** .5 / 8, "closed sides")):
        for d in (3, 2, 1):
            R = [r for r in load(f) if r["d"] == d]
            x = np.array([1 / (r["n0"] * q) for r in R for q in r["q2"][:4]])
            y = np.array([v for r in R for v in r["kappa"][:4]])
            e = np.array([v for r in R for v in r["err"][:4]])
            c, m, ls = st[d]
            a.errorbar(x, y, e, fmt=m, ms=3.5, lw=.8, color=c, label=f"$d={d}$")
            u = np.array([0, .32 if d < 3 else .13])
            a.plot(u, k0 + (d - 1) / 2 * u, color=c, lw=1, ls=ls)
        a.set(xlabel=r"$1/(\bar n\,h_q)$", title=t, xlim=(-.01, .33), ylim=(.25, .58))
    ax[0].set_ylabel(r"stiffness $\kappa(q)$")
    ax[0].legend(loc="lower right")
    return save(fig, "counting")


def closed():
    """T3b: correlation length over width against J, closed sides, two heights of the towers."""
    import m2_critical as C
    fig, ax = panels(2.9, sharey=True)
    col = {8: "#9ecae1", 12: "#5aa0cf", 16: "#2b7bba", 24: "#0b4a8a", 32: ORANGE}
    mk = {8: "o", 12: "s", 16: "^", 24: "D", 32: "v"}
    for a, sh, t in ((ax[0], 2, r"$\bar n=2L$"), (ax[1], 4, r"$\bar n=4L$")):
        for L, rs in sorted(C.load(sh).items()):
            P = []
            for r in sorted(rs, key=lambda r: (r["J"], r["o"])):
                s = C.sums(r, r["J"])[0]
                k = np.array([C.values(s.sum(0) - s[i], L)[0] for i in range(C.NB)])
                P.append((r["J"], C.values(s.sum(0), L)[0], np.sqrt((C.NB - 1) * k.var()), r["o"]))
            P = np.array(P)
            m = P[:, 3] == 0
            a.errorbar(P[m, 0], P[m, 1], P[m, 2], fmt=mk[L] + "-", ms=4, lw=1.1, color=col[L], mec="#1a3a5a" if L < 16 else col[L], mew=.5, label=f"$L={L}$")
            if (~m).any():
                a.errorbar(P[~m, 0] + .008, P[~m, 1], P[~m, 2], fmt=mk[L], ms=5, mfc="white", color=col[L], label=f"$L={L}$, ordered start")
        a.set(xlabel="$J$", title=t, xticks=[2.65, 2.75, 2.85, 2.95], xlim=(2.62, 2.98), ylim=(0, 1.7))
        a.legend(loc="upper left")
    ax[0].set_ylabel(r"$\xi/L$")
    return save(fig, "closed")


def source():
    """T4: the lapse around a disc of other coupling, and what acts as its source."""
    R, F = load("results_source_fit.json"), load("results_source_first_order.json")
    fig, (a, b) = panels()
    for k, lab, c, m, ls in (("1.5_64_0.12", r"$J=1.5$, $\bar n=64$", ORANGE, "o", "-"), ("1.5_128_0.12", r"$J=1.5$, $\bar n=128$", GREY, "^", ":"), ("2.8_64_0.3", r"$J=2.8$, $\bar n=64$", BLUE, "s", "--")):
        p = np.array(R[k]["profile"])
        a.errorbar(p[:, 0], 100 * p[:, 1], 100 * p[:, 2], fmt=m, ms=4, lw=.9, color=c, label=lab)
        a.plot(p[:, 0], 100 * p[:, 3], color=c, lw=1.1, ls=ls)
    a.axhline(0, color="0.85", lw=.8, zorder=0)
    a.axvspan(0, 2.58, color="0.94", zorder=0)
    a.set(xlabel="distance from the middle of the disc", ylabel="change of the lapse (%)", xlim=(0, 9.6), ylim=(-19, 7), yticks=[-15, -10, -5, 0, 5])
    a.legend(loc="lower right")
    for J, c, m, dx in ((1.5, ORANGE, "o", -.012), (2.8, BLUE, "s", .012)):
        v = np.array([x for r in F if r["J"] == J for x in r["ratio"]])
        b.errorbar(np.array(F[0]["q2"]) + dx, v.mean(0), v.std(0, ddof=1) / len(v) ** .5, fmt=m, ms=4, lw=.9, color=c, label=f"$J={J}$")
    b.axhline(1, color="0.8", lw=.8, zorder=0)
    b.set(xlabel=r"$h_q$", ylabel="source / energy for each layer", xlim=(0, 1.95), ylim=(.8, 1.04))
    b.legend(loc="lower left")
    return save(fig, "source")


if __name__ == "__main__":
    counting(), closed(), source()
