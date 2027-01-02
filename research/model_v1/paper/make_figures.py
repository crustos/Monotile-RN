"""The figures of chair_directors.tex.  critical, hinges, slices, even and history: from the results_*.json files one folder up.  cut and lapse: from
line_and_plane_results.json.  chair and edges: drawings, no data.  tiling.png is not drawn here.  react is not in the paper; --all draws it.
python3 make_figures.py (needs matplotlib)"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
load = lambda n: json.load(open(os.path.join(HERE, "..", n)))
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "pdf.fonttype": 42, "axes.titlelocation": "left",
                     "savefig.bbox": "tight", "lines.linewidth": 1.2})
MK = ["o", "s", "^", "D", "v", "P"]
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


def critical():
    rows, fit = load("results_director_critical.json"), load("results_director_fit.json")
    fig, (a, b) = panels()
    Ls = sorted({r["L"] for r in rows if r["model"] == "law"})
    for i, L in enumerate(Ls):
        r = sorted((x for x in rows if x["model"] == "law" and x["L"] == L), key=lambda x: x["J"])
        a.errorbar([x["J"] for x in r], [x["U"][0] for x in r], [x["U"][1] for x in r], marker=MK[i], ms=3.5, color=plt.cm.viridis(0.05 + 0.15 * i), label=f"L = {L}", capsize=1.5)
    a.set(xlabel="coupling J", ylabel=r"moment ratio $\langle m^4\rangle/\langle m^2\rangle^2$", xticks=[1.44, 1.445, 1.45, 1.455, 1.46])
    a.legend(ncols=2, loc="upper right", columnspacing=0.8, handlelength=1.4, bbox_to_anchor=(1.02, 1.05))
    a.set_ylim(1.03, 1.50)
    t = [x for x in fit["tie_at_fixed_xi_over_L"] if x["xi_over_L"] == 0.475]
    b.errorbar([x["L"] for x in t], [x["tie"][0] for x in t], [x["tie"][1] for x in t], marker="o", ms=4, color=BLUE, capsize=2)
    p = [x for x in rows if x["model"] == "potts"]
    b.errorbar([x["L"] for x in p], [x["tie"][0] for x in p], [x["tie"][1] for x in p], marker="s", ms=4, color=ORANGE, ls="--", capsize=2)
    b.text(8, 3.12, "director law", color=BLUE)
    b.text(8, 1.17, "Potts antiferromagnet", color=ORANGE)
    b.set(xscale="log", xlabel="lattice size L", ylabel="correlation along / across", ylim=(0.6, 3.9), xticks=[8, 12, 16, 24, 32, 48])
    b.set_xticklabels([8, 12, 16, 24, 32, 48])
    b.minorticks_off()
    save(fig, "critical")


def hinges():
    s, o = load("results_hinge_scaling.json"), load("results_hinge_ordered.json")
    fig, (a, b) = panels()
    for i, L in enumerate((8, 16, 24)):
        r = [x for x in s if x["X"] == L and x["r"] >= 1 and x["r"] + 0.5 < L / 2]
        a.errorbar([(x["r"] + 0.5) / L for x in r], [L * L * x["f"] for x in r], [L * L * x["err"] for x in r], marker=MK[i], ms=4, capsize=2,
                   ls="none" if L == 24 else "-", color=[BLUE, ORANGE, "black"][i], label=f"L = {L}")
    a.set(xlabel="distance of the hinges, r / L", ylabel=r"force, $L^2\,[F(r+1)-F(r)]$", ylim=(0, 4.6), xlim=(0.06, 0.48))
    a.legend()
    names = {30: "across the slit", 90: "in the slit", 150: "along the hinge"}
    for i, J in enumerate((3.0, 5.0)):
        for k, c in enumerate((30, 90, 150)):
            r = [x for x in o if x["J"] == J and x["cls"] == c]
            b.errorbar(k + 0.16 * (2 * i - 1), sum(x["f"] for x in r), sum(x["err"] ** 2 for x in r) ** 0.5, marker=MK[i], ms=5, capsize=3, color=[BLUE, ORANGE][i], ls="none", label=f"J = {J:g}" if k == 0 else None)
    b.set(xticks=range(3), xlim=(-0.5, 2.5), ylim=(0, 0.07), ylabel="cost per length of hinge", xlabel="direction of the missing director")
    b.set_xticklabels([names[c] for c in (30, 90, 150)])
    b.legend(loc="upper left")
    save(fig, "hinges")


def cut():
    d = json.load(open(os.path.join(HERE, "line_and_plane_results.json")))
    fig, (a, b) = panels()
    a.plot(d["spectre_pairs_cut"], d["spectre_free_bits"], "o", ms=4.5, color=BLUE)
    a.plot([0, 180], [0, 90], ":", color=GREY, lw=1)
    a.plot(d["plane_rows"], d["plane_free_bits"], "s", ms=4.5, color=ORANGE)
    a.plot([0, 50], [-0.339 + 0.4422 * x for x in (0, 50)], "-", color=ORANGE, lw=1)
    a.text(118, 45, "Spectre tiling,\npairs cut", color=BLUE, fontsize=8)
    a.text(60, 16, "critical plane, rows cut", color=ORANGE, fontsize=8)
    a.text(62, 52, "half the\npairs cut", color=GREY, fontsize=8, ha="center")
    a.set(xlabel="size of the boundary", ylabel="free bits of the region", xlim=(0, 185), ylim=(0, 95))
    for k, m, c, ls, l in (("share_critical_wide", "o", BLUE, "-", "critical, wide"), ("share_gapped_wide", "s", ORANGE, "--", "gapped, wide"), ("share_critical_narrow", "^", GREY, ":", "critical, narrow")):
        b.plot(d["share_distance"], d[k], marker=m, ms=4.5, color=c, ls=ls, label=l)
    b.set(xscale="log", xticks=d["share_distance"], xlabel="distance of the energy from the cut", ylabel="response / first-law value", ylim=(0, 1.05))
    b.set_xticklabels(d["share_distance"])
    b.minorticks_off()
    b.legend(loc="lower left")
    save(fig, "cut")


def lapse():
    d = json.load(open(os.path.join(HERE, "line_and_plane_results.json")))
    fig, (a, b) = panels()
    a.axhline(0, color="0.8", lw=0.8, zorder=0)
    a.plot(d["link_distance"], [1.0] * 5, "o-", ms=4.5, color=BLUE)
    a.plot(d["link_distance"], d["link_agreement_lambda_0.3"], "s--", ms=4.5, color=ORANGE)
    a.text(70, 0.87, "scales all of the energy", color=BLUE, ha="right")
    a.text(70, 0.10, "scales only the agreement", color=ORANGE, ha="right")
    a.set(xlabel="distance from the energy (bonds)", ylabel="link / first-law value", ylim=(-0.2, 1.12), xticks=d["link_distance"])
    x = np.array([5, 65])
    b.plot(x, 1e3 * d["force_g"] / 2 * d["force_E"] ** 2 * (1 - x / d["force_n"]), "-", color=GREY, label=r"$\frac{g}{2}E_1E_2\,(1-s/n)$")
    b.plot(d["force_distance"], [1e3 * f for f in d["force"]], "o", ms=4.5, color=BLUE, label="measured")
    b.set(xlabel="distance s of two excitations (bonds)", ylabel=r"attraction ($\times10^{-3}$)", ylim=(0, 27), xticks=d["force_distance"])
    b.legend(loc="lower left")
    save(fig, "lapse")


def slices():
    r, c = load("results_slices_order.json"), load("results_slices_census.json")
    fig, (a, b) = panels()
    for sel, lab, m, col, ls in ((lambda x: x == "torus", "flat torus", "o", BLUE, "-"), (lambda x: x == "sphere", "box boundary", "^", GREY, ":"),
                                 (lambda x: x.startswith("engine slice, "), "fluctuating slices", "s", ORANGE, "--")):
        q = sorted((x for x in r if sel(x["space"]) and x["J"] == 2.5), key=lambda x: x["cubes"])
        a.errorbar([x["cubes"] for x in q], [x["n_overlap2"][0] for x in q], [x["n_overlap2"][1] for x in q], marker=m, ms=4.5, color=col, ls=ls, capsize=2, label=lab)
    a.axhline(1, color="0.8", lw=0.8, zorder=0)
    a.text(1900, 0.66, "no order", color=GREY, fontsize=8, ha="right")
    a.set(xscale="log", yscale="log", xlabel="number of cubes n", ylabel=r"$n\,\times$ squared overlap", xticks=[200, 500, 1000, 2000], ylim=(0.5, 8000), yticks=[1, 10, 100, 1000])
    a.set_xticklabels([200, 500, 1000, 2000])
    a.set_yticklabels([1, 10, 100, 1000])
    a.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    a.legend(loc="upper left")
    tot = {}
    for x in c:
        for k, v in x["edge_degrees"].items():
            k = min(int(k), 9)
            tot[k] = tot.get(k, 0) + v
    n = sum(tot.values())
    ks = range(3, 10)
    bars = b.bar(ks, [tot.get(k, 0) / n for k in ks], color=[ORANGE if k in (3, 5, 7) else "0.8" if k == 9 else BLUE for k in ks], width=0.75)
    for k, h in zip(ks, bars):
        if k in (3, 5, 7):
            h.set_hatch("///")
            h.set_edgecolor("white")
    b.legend([bars[0], bars[1], bars[6]], ["odd", "even", "both"], title="number of cubes")
    b.set(xlabel="cubes meeting at an edge", ylabel="share of edges, 12 slices", xticks=list(ks))
    b.set_xticklabels([3, 4, 5, 6, 7, 8, "9+"])
    save(fig, "slices")
    print("odd share pooled", sum(sum(v for k, v in x["edge_degrees"].items() if int(k) % 2) for x in c) / n)


def even():
    """Stage S6: order on spaces with only even edges, and the change from crumpled to tree-like spaces."""
    d = load("results_even.json")
    fig, (a, b) = panels()

    def mean(v):
        return np.mean(v), np.std(v, ddof=1) / len(v) ** 0.5
    for lg, lab, m, col, ls in (((1, 0.7), "even, flat with rare hinges", "o", BLUE, "-"), ((0, 0.1), "even, crumpled", "D", "#5B9BD0", "-"),
                                ((1.2, 0.1), "even, tree-like", "v", GREY, ":")):
        g = {}
        for x in d["phases"]:
            if (x["lam"], x["gam"]) == lg:
                g.setdefault(x["n"], []).append(x["n"] * x["m2"])
        v = [mean(g[n]) for n in sorted(g)]
        a.errorbar(sorted(g), [q[0] for q in v], [q[1] for q in v], marker=m, ms=4.5, color=col, ls=ls, capsize=2, label=lab)
    q = sorted((x for x in load("results_slices_order.json") if x["space"].startswith("engine slice, ") and x["J"] == 2.5), key=lambda x: x["cubes"])
    a.errorbar([x["cubes"] for x in q], [x["n_overlap2"][0] for x in q], [x["n_overlap2"][1] for x in q], marker="s", ms=4.5, color=ORANGE, ls="--", capsize=2, label="mostly odd edges")
    a.axhline(1, color="0.8", lw=0.8, zorder=0)
    a.text(4400, 0.62, "no order", color=GREY, fontsize=8, ha="right")
    a.set(xscale="log", yscale="log", xlabel="number of cubes n", ylabel=r"$n\,\times$ order squared", xticks=[200, 500, 1000, 2000, 4000], ylim=(0.45, 2e5), yticks=[1, 10, 100, 1000])
    a.set_xticklabels([200, 500, "1k", "2k", "4k"])
    a.set_yticklabels([1, 10, 100, "1k"])
    a.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    a.legend(loc="upper left", fontsize=8)
    for J, lab, m, col, ls in ((0, "without directors", "o", GREY, "--"), (2, "with directors, J = 2", "s", BLUE, "-")):
        g = {}
        for x in d["change"]:
            if x["J"] == J and x["n"] == 1728:
                g.setdefault(x["lam"], []).append(x["V"])
        v = [mean(g[l]) for l in sorted(g)]
        b.errorbar(sorted(g), [q[0] for q in v], [q[1] for q in v], marker=m, ms=4.5, color=col, ls=ls, capsize=2, label=lab)
    b.text(1.21, 1.53, "tree-like", color="black", fontsize=8, va="center", ha="right")
    b.text(0.79, 0.17, "crumpled", color="black", fontsize=8, va="center")
    b.set(xlabel=r"coupling $\lambda$", ylabel="vertices per cube", ylim=(0, 2.5))
    b.legend(loc="upper left", fontsize=8)
    save(fig, "even")


def history():
    """Stage S7b: one universe in time, and how it grows with its volume when the time allowed grows as n^(1/3)."""
    d = [x for x in load("results_causal.json")["grow"] if x["gam"] == 0.1]
    fig, (a, b) = panels()
    for n0, col, m, ls in ((1024, "#5B9BD0", "o", "--"), (4096, BLUE, "s", "-")):
        y = np.mean([x["profile"] for x in d if x["k"] == 8 and x["n0"] == n0], 0)
        t = np.arange(len(y)) - (len(y) - 1) // 2
        k = np.abs(t) <= 12
        a.plot(t[k], y[k], marker=m, ms=3, color=col, ls=ls, label=f"{n0} cubes")
    a.set(xlabel="time from the middle", ylabel="cubes at that time", xticks=[-12, -6, 0, 6, 12])
    a.set_ylim(0, 1.35 * a.get_ylim()[1])
    a.legend(loc="upper left", fontsize=8)
    v = [x for x in d if (x["k"], x["n0"]) in ((4, 512), (5, 1000), (6, 1728), (8, 4096))]
    for key, lab, m, col in (("distance", "mean distance", "o", BLUE), ("spread", "length in time", "s", ORANGE)):
        n0 = sorted({x["n0"] for x in v})
        n = [np.mean([x["n"] for x in v if x["n0"] == q]) for q in n0]
        y = [np.mean([x[key] for x in v if x["n0"] == q]) for q in n0]
        for q in v:
            b.plot(q["n"], q[key], m, ms=3.5, color=col, mfc="white")
        b.plot(n, y, "-", color=col, lw=1.4)
        b.plot(n, [y[0] * (x / n[0]) ** (1 / 3) for x in n], ":", color=col, lw=1.2)
        b.text(n[-1], y[-1] * (0.72 if key == "spread" else 0.78), lab, color=col, fontsize=8, ha="right", va="center")
    b.plot([], [], ":", color="black", lw=1.2, label="three-dimensional growth")
    b.set(xscale="log", yscale="log", xlabel="number of cubes n", ylabel="steps", ylim=(2, 28), xticks=[500, 1000, 2000, 4000], yticks=[2, 5, 10, 20])
    b.set_xticklabels([500, "1k", "2k", "4k"])
    b.set_yticklabels([2, 5, 10, 20])
    b.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    b.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    b.legend(loc="upper left", fontsize=8)
    save(fig, "history")


def first():
    """Stage S8: share of the first-law value against the distance, and the directors' share over that of the Ising chain."""
    D = load("results_first.json")
    get = lambda name, *k: next(x for x in D[name] if [round(v, 3) for v in x["job"][1][:3]] == list(k))["rows"][:4]
    d, i, g = get("long", 2.547, 256, 96), get("ising", .441, 256, 48), get("share", 2.0, 128, 48)
    fig, (a, b) = panels()
    for v, lab, m, col, ls in ((d, "directors, critical", "o", BLUE, "-"), (i, "Ising, critical", "D", "#5B9BD0", "--"), (g, "directors, gapped", "v", GREY, ":")):
        a.plot([q["x"] for q in v], [q["share"]["1e-06"] for q in v], marker=m, ms=4, ls=ls, color=col, label=lab)
    a.set(xscale="log", xlabel="distance from the cut", ylabel="share of the first-law value", ylim=(0, 1.75), yticks=[0, .5, 1])
    a.axhline(1, color="0.8", lw=.8, zorder=0)
    a.legend(loc="upper left", fontsize=8)
    for e, lab, m, col, ls in (("1e-06", "weight $10^{-6}$", "o", BLUE, "-"), ("0.0001", "weight $10^{-4}$", "s", "#5B9BD0", "--"), ("0.01", "weight $10^{-2}$", "v", GREY, ":")):
        b.plot([q["x"] for q in d], [q["share"][e] / p["share"][e] for q, p in zip(d, i)], marker=m, ms=4, ls=ls, color=col, label=lab)
    b.axhline(1, color="0.8", lw=.8, zorder=0)
    b.set(xscale="log", xlabel="distance from the cut", ylabel="directors / Ising", ylim=(.95, 1.27), yticks=[1, 1.05, 1.1, 1.15])
    b.legend(loc="upper left", fontsize=8)
    for x in (a, b):
        x.set_xticks([4, 8, 16, 32])
        x.set_xticklabels([4, 8, 16, 32])
        x.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    save(fig, "first")


def pull():
    """Stage S9: a lapse on the directors.  Cost of extra layers of cubes over l columns, and the fall of the two lightest excitations."""
    import sys
    sys.path.insert(0, os.path.join(HERE, ".."))
    from m1_lapse import read_fall
    D = load("results_lapse.json")
    fig, (a, b) = panels()
    r = next(x for x in D["layers"] if x["job"][1][0] == 2.547)["rows"]
    for kind, lab, m, col, ls in (("agree", "only the agreement scaled", "s", ORANGE, "--"), ("layer", "extra layers of cubes", "o", BLUE, "-")):
        v = [x for x in r if x["kind"] == kind]
        a.plot([x["l"] for x in v], [x["G"] for x in v], marker=m, ms=4, ls=ls, color=col, label=lab)
    a.set(xlabel="columns with extra time", ylabel="cost at second order", ylim=(0, 1.25), xticks=[0, 8, 16, 24, 32], xlim=(0, 34), yticks=[0, .25, .5, .75, 1])
    a.legend(loc="upper left", fontsize=8)
    t = {1.5: 10, 1.75: 10, 2.: 12, 2.25: 12}
    for name, lab, m, col, ls in (("y-", "lightest excitation", "o", BLUE, "-"), ("y+", "the next one", "s", ORANGE, "--")):
        v = [(x["job"][1][0], *read_fall(x, name, t=t[x["job"][1][0]] if name == "y-" else 8)[0]) for x in D["fall"] + D["near"] if "ising" not in x["job"][1]]
        b.plot([x[2] for x in v], [x[3] for x in v], marker=m, ms=4, ls=ls, color=col, label=lab)
    x = np.linspace(.01, 1, 50)
    b.plot(x, x / np.sinh(x), ":", color=GREY, label="Ising model")
    b.set(xlabel="energy at rest", ylabel="fall / gradient", xlim=(0, 1), ylim=(0, 1.55), yticks=[0, .25, .5, .75, 1])
    b.legend(loc="upper right", fontsize=8)
    save(fig, "pull")


def layers():
    """Stage S10: stiffness of the lapse from the number of ways to line up the layers; the lapse around columns with more energy."""
    import sys
    sys.path.insert(0, os.path.join(HERE, ".."))
    import m1_layers as L
    D = load("results_layers.json")
    fig, (a, b) = panels()
    free = [r for r in D["long"] if len(r["job"][1]) == 8]
    for rows, lab, m, col, ls in ((free, "no matter", "^", GREY, ":"), ([r for r in D["long"] if r["job"][1][2] == 1 and len(r["job"][1]) == 7], "directors, J = 1", "s", "#5B9BD0", "--"),
                                  ([r for r in D["long"] if r["job"][1][2] == 10], "directors, J = 10", "o", BLUE, "-")):
        v = sorted((2 * np.pi * (i + 1) / r["job"][1][0], 1 / r["inv"][i], r["dinv"][i] / r["inv"][i] ** 2) for r in rows for i in range(6 if r["job"][1][0] == 16 else 2) if r["job"][1][0] == 16 or i < 2)
        x = sorted({round(q[0], 6) for q in v})
        y = [(np.average([q[1] for q in v if abs(q[0] - p) < 1e-5], weights=[q[2] ** -2 for q in v if abs(q[0] - p) < 1e-5]), sum(q[2] ** -2 for q in v if abs(q[0] - p) < 1e-5) ** -.5) for p in x]
        a.errorbar(x, [q[0] for q in y], [q[1] for q in y], marker=m, ms=4, ls=ls, lw=1.2, color=col, label=lab, capsize=2)
    a.axhline(3 / 8, color="0.8", lw=.8, zorder=0)
    a.set(xlabel="wave number", ylabel="stiffness of the lapse", ylim=(0, .72), xlim=(0, 2.5))
    a.legend(loc="upper left", fontsize=8)
    R = [r for r in D["block"] if r["job"][1][2] == 1]
    k = L.kappa([r for r in D["long"] if r["job"][1][2] == 1 and len(r["job"][1]) == 7])[0]
    v = np.mean([r["viol"][0] for r in D["long"] if r["job"][1][2] == 1 and len(r["job"][1]) == 7])
    x = np.arange(-12, 20)
    for s, lab, m, col, ls in ((-1, "less energy", "s", "#5B9BD0", "--"), (1, "more energy", "o", BLUE, "-")):
        n = np.array([r["n"] for r in R if (r["job"][1][3] > 1) == (s > 0)]) / 128
        b.errorbar(x - 3.5, n.mean(0)[x % 32], n.std(0, ddof=1)[x % 32] / len(n) ** .5, marker=m, ms=3, ls="", color=col, label=lab, capsize=0, lw=1)
        b.plot(x - 3.5, 1 + L.profile(32, 8, s * .015 * v, k, linear=False)[x % 32], ls=ls, color=col, lw=1.2)
    b.axvspan(-4, 4, color="0.92", zorder=0)
    b.set(xlabel="distance from the middle of the block", ylabel="lapse", ylim=(.5, 1.75), yticks=[.6, .8, 1, 1.2, 1.4])
    b.legend(loc="upper right", fontsize=8)
    save(fig, "layers")


def towers():
    """Stage S11: order of the directors against the strength of the ties, and the lapse around towers with more energy."""
    import sys
    sys.path.insert(0, os.path.join(HERE, ".."))
    import m1_towers as T
    D = load("results_towers.json")
    fig, (a, b) = panels()
    for L, m, col, ls in ((8, "^", GREY, ":"), (12, "s", "#5B9BD0", "--"), (16, "o", BLUE, "-")):
        v = {}
        for r in D["scan"] + D["ties"] + D["turn"]:
            j = r["job"][1]
            if j[0] == L and j[2] == 10 and (len(j) < 9 or not j[8]) and j[3] <= 3:
                v.setdefault(j[3], []).append((r["U"], r["dU"]))
        x = sorted(v)
        y = [np.average([q[0] for q in v[f]], weights=[q[1] ** -2 for q in v[f]]) for f in x]
        e = [sum(q[1] ** -2 for q in v[f]) ** -.5 for f in x]
        a.errorbar(x, y, e, marker=m, ms=4, ls=ls, lw=1.2, capsize=2, color=col, label=f"{L} x {L} towers")
    a.axhline(2, color="0.85", lw=.8, zorder=0)
    a.axhline(1, color="0.85", lw=.8, zorder=0)
    a.text(3.05, 2.03, "no order", fontsize=7, color="#6B6B6B", ha="right", va="bottom")
    a.text(1.0, 1.03, "full order", fontsize=7, color="#6B6B6B", va="bottom")
    a.set(xlabel="strength of the ties f", ylabel="fourth-moment ratio", ylim=(.9, 3), xlim=(.9, 3.1), xticks=[1, 1.5, 2, 2.5, 3], yticks=[1, 1.5, 2])
    a.legend(loc="upper left", fontsize=8)
    k = T.kappa([r for n in ("column", "lapse") for r in D[n] if r["job"][1][2] == 1])[0]
    v = next(r["viol"][0] for r in D["column"] if r["job"][1][2] == 1)
    p = T.predict(12, 48, .1 * v, 4, k)[1:3].mean(0)
    x = np.arange(-4, 8)
    for s, lab, m, col, ls in ((-1, "less energy", "s", "#5B9BD0", "--"), (1, "more energy", "o", BLUE, "-")):
        n = np.array([r["n"] for r in D["block"] if r["job"][1][2] == 1 and r["job"][1][3] * s > 0]) / 48
        n = np.array([(q[1:3].mean(0) + q[:, 1:3].mean(1)) / 2 for q in n])
        n = (n + n[:, (3 - np.arange(12)) % 12]) / 2
        b.errorbar(x - 1.5, n.mean(0)[x % 12], abs(n[0] - n[1])[x % 12] / 2, marker=m, ms=4, ls="", lw=1, color=col, label=lab)
        b.plot(x - 1.5, 1 + s * p[x % 12], ls=ls, lw=1.2, color=col)
    b.axvspan(-2, 2, color="0.92", zorder=0)
    b.set(xlabel="distance from the middle of the block", ylabel="lapse", ylim=(.85, 1.27), yticks=[.9, 1, 1.1])
    b.legend(loc="upper right", fontsize=8)
    save(fig, "towers")


def react():
    s, g = load("results_react_scan.json") + load("results_react_seeds.json"), load("results_react_control.json")
    fig, (a, b) = panels(sharey=True)
    a.axhspan(0.7, 0.777, color="0.93", zorder=0)
    a.text(3.95, 0.7435, "smoothing asked for\nin advance", color=GREY, fontsize=8, ha="right", va="center")
    for i, c in enumerate((0, 1, 2, 4, 8)):
        v = [x["odd"] for x in s if x["copies"] == c and x["J"] in (0.0, 2.5)]
        off = np.linspace(-0.14, 0.14, len(v)) if len(v) > 1 else [0]
        a.plot(i + np.array(off), v, "o", ms=3.5, color=BLUE, mfc="white")
        if len(v) > 1:
            a.errorbar(i + 0.28, np.mean(v), np.std(v, ddof=1) / len(v) ** 0.5, marker="D", ms=4, color=ORANGE, capsize=2)
    a.plot([], [], "o", ms=3.5, color=BLUE, mfc="white", label="one run")
    a.errorbar([], [], [], marker="D", ms=4, color=ORANGE, capsize=2, ls="none", label="mean of five")
    a.legend(loc="upper left", ncols=2, columnspacing=1, bbox_to_anchor=(-0.02, 1.06))
    a.set(xticks=range(5), xlabel="copies of the director field, J = 2.5", ylabel="share of odd edges", ylim=(0.71, 0.875), xlim=(-0.4, 4.5))
    a.set_xticklabels([0, 1, 2, 4, 8])
    x0 = next(x["odd"] for x in s if x["copies"] == 2 and x["J"] == 2.5)
    b.plot(range(6), [x0] + [x["odd"] for x in g], "s-", ms=4, color=GREY)
    b.set(xlabel="strength g of a smoothing term put in by hand", xticks=range(6))
    b.set_xticklabels(["0"] + [f"{x['g']:g}" for x in g])
    b.annotate("runs stuck", (5, g[-1]["odd"]), (4.95, 0.822), ha="center", fontsize=8, color=GREY)
    save(fig, "react")


def cube_faces(x, y, z, d=1.0):
    v = np.array([[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)]) * d + np.array([x, y, z])
    return [v[list(q)] for q in ((0, 1, 3, 2), (4, 5, 7, 6), (0, 1, 5, 4), (2, 3, 7, 6), (0, 2, 6, 4), (1, 3, 7, 5))]


def shade(color, face):
    """Three tones by the axis of the face, so that the solid reads as one."""
    n = np.abs(np.cross(face[1] - face[0], face[2] - face[0]))
    w = (0.86, 0.70, 1.0)[int(np.argmax(n))]
    return tuple(w * c for c in matplotlib.colors.to_rgb(color))


def chair():
    """A drawing, no data: the chair, eight of them around a point, and one ordered state of the directors."""
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    fig = plt.figure(figsize=(W, 2.3))
    axs = [fig.add_axes([x, -0.02, 0.33, 0.96], projection="3d") for x in (0.0, 0.33, 0.67)]
    tone = ["#7FA8CC", "#E3A777"]

    def solid(ax, cells, color, shift=(0, 0, 0)):
        fs = [f + np.array(shift) for c in cells for f in cube_faces(*c)]
        ax.add_collection3d(Poly3DCollection(fs, facecolors=[shade(color, f) for f in fs], edgecolors="white", linewidths=0.5))

    solid(axs[0], [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1) if (x, y, z) != (1, 0, 1)], tone[0])
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1):
                corner = (3 * a, 3 * b, 3 * c)
                cells = [(2 * a + x, 2 * b + y, 2 * c + z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
                solid(axs[1], [q for q in cells if q != corner], tone[(a + b + c) % 2], (0.55 * a, 0.55 * b, 0.55 * c))
    for x in range(3):
        for y in range(3):
            for z in range(2):
                e = np.eye(3)[(x + y + z) % 2] * 0.36
                m = np.array([x, y, z]) + 0.5
                axs[2].plot(*zip(m - e, m + e), color=[BLUE, ORANGE][(x + y + z) % 2], lw=3.2, solid_capstyle="round")
    for i in range(4):
        for j in range(4):
            axs[2].plot([i, i], [j, j], [0, 2], color="0.8", lw=0.5, zorder=0)
        for k in range(3):
            axs[2].plot([i, i], [0, 3], [k, k], color="0.8", lw=0.5, zorder=0)
            axs[2].plot([0, 3], [i, i], [k, k], color="0.8", lw=0.5, zorder=0)
    for ax, lim, l in zip(axs, ((2, 2, 2), (4.55,) * 3, (3, 3, 2)), "abc"):
        ax.set(xlim=(0, lim[0]), ylim=(0, lim[1]), zlim=(0, lim[2]))
        ax.set_box_aspect(lim, zoom={"a": 0.85, "b": 1.05, "c": 0.98}[l])
        ax.view_init(22, -58)
        ax.set_axis_off()
        ax.text2D(0.06, 0.93, l, transform=ax.transAxes, fontweight="bold", fontsize=10)
    save(fig, "chair")


def edges():
    """A drawing, no data: directors around an edge seen end on, for four and for three cubes."""
    fig, ax = plt.subplots(1, 3, figsize=(W, 2.35), layout="constrained")
    for a, k, inplane, l in zip(ax, (4, 3, 3), (True, True, False), "abc"):
        e = [np.array([np.cos(t), np.sin(t)]) for t in np.pi / 2 + 2 * np.pi * np.arange(k) / k]
        for i in range(k):
            u, v = e[i], e[(i + 1) % k]
            q = np.array([[0, 0], u, u + v, v, [0, 0]])
            a.plot(q[:, 0], q[:, 1], color="0.55", lw=0.9, zorder=1)
            m = (u + v) / 2
            if inplane or i % 2 == 1:
                a.plot(*zip(m - 0.3 * u, m + 0.3 * u), color=[BLUE, ORANGE][i % 2] if k == 4 or not inplane else BLUE, lw=3.2, solid_capstyle="round")
            else:
                a.plot(*m, "o", ms=8, mfc="white", mec=BLUE, mew=1.6)
                a.plot(*m, "o", ms=2.6, color=BLUE)
        if not inplane:
            a.plot([0, e[0][0]], [0, e[0][1]], color=ORANGE, lw=3.2, ls=(0, (1.2, 1)), zorder=2)
            a.annotate("clash", (0.03, 0.62), (0.62, 1.12), color=ORANGE, fontsize=8, ha="left", va="center", arrowprops=dict(arrowstyle="-", color=ORANGE, lw=0.8))
        a.plot(0, 0, "o", ms=4, color="black", zorder=3)
        a.set_aspect("equal")
        a.set(xlim=(-1.15, 1.15), ylim=(-1.15, 1.25))
        a.axis("off")
        a.set_title({"a": "four cubes", "b": "three cubes, missing\ndirector along the edge", "c": "three cubes, missing\ndirector across the edge"}[l], fontsize=8, loc="center")
        a.text(0.0, 1.04, l, transform=a.transAxes, fontweight="bold", fontsize=10)
    save(fig, "edges")


if __name__ == "__main__":
    critical()
    hinges()
    cut()
    lapse()
    slices()
    chair()
    edges()
    even()
    history()
    first()
    pull()
    layers()
    towers()
    if "--all" in sys.argv:
        react()
