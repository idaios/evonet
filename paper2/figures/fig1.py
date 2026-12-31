"""Figure 1. The model and the 2024 Fig. 6 revisited (manuscript section 2.1).

A: schematic of the evonet genotype-phenotype map.
B: generations to two endpoints, with and without a network (same fitness function exp(-sqrt(d)/5)):
   mean fitness 0.95 (the 2024 criterion) and more than half the population optimal (load-free).
C: mutational load (1 - mean fitness at mutation-selection balance), log scale: the network, the direct map at the
   same rate per genome (every mutation harmful, load ~ 1 - exp(-mu)) and at the same rate per site (mu/60: 10 of the
   network's 600 sites; equivalent to a 600-site genome with 590 neutral filler sites), and the load predicted for a
   network genotype drawn at random from its optimum plateau (mu x the harmful share of the neutral-walk null).

Data: results/paper2024/analysis_fig6.txt (written by experiments/paper2024/analyze_paper2024.py).
Usage: python -I fig1.py [path/to/analysis_fig6.txt]
"""
import math
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Rectangle  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "results/paper2024/analysis_fig6.txt")

ROW = re.compile(r"mu([\d.]+)\s+capped\s+(\d+)/\s*(\d+)\s+median\s+(\d+)\s+\[\s*(\d+),\s*(\d+)\]"
                 r"(?:\s+>50% optimal: \d+/\d+ runs, median (\d+))?"
                 r"(?:.*?capped runs: mean fitness ([\d.]+))?"
                 r"(?:.*?3000 generations past 0.95(?: \(\d+ runs\))?: ([\d.]+))?"
                 r"(?:.*?neigh_worse ([\d.]+).*?null_worse ([\d.]+))?")


def parse(path):
    """Return {section header: [row dicts]} for every arm in analysis_fig6.txt."""
    out, cur = {}, None
    for line in open(path):
        s = line.strip()
        m = ROW.match(s)
        if m:
            mu, ncap, n, med, lo, hi, opt, capfit, postfit, nw, uw = m.groups()
            out[cur].append(dict(mu=float(mu), ncap=int(ncap), n=int(n), med=int(med), lo=int(lo),
                                 hi=int(hi), opt=int(opt) if opt else None,
                                 capfit=float(capfit) if capfit else None,
                                 postfit=float(postfit) if postfit else None,
                                 neigh_worse=float(nw) if nw else None, null_worse=float(uw) if uw else None))
        elif line.startswith("  ") and not line.startswith("    ") and s:
            cur = s
            out[cur] = []
    return out


def schematic(ax):
    ax.set_axis_off()
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.grid(False)
    bits = {"cis": "1100101011", "trans": "0110100110"}
    ys = [8.2, 5.6, 3.0]
    for k, y in enumerate(ys):
        ax.text(0.0, y + 0.35, f"gene {k + 1}", fontsize=6.5, color=style.INK, va="center")
        for j, (lab, b) in enumerate(bits.items()):
            x0 = 1.7 + j * 2.5
            for i, c in enumerate(b[k:] + b[:k]):
                ax.add_patch(Rectangle((x0 + i * 0.22, y), 0.2, 0.7, lw=0,
                                       color=style.BLUE if c == "1" else "#dbe8f8"))
            if k == 0:
                ax.text(x0 + 1.1, y + 1.05, "cis (R1)" if lab == "cis" else "trans (R2)",
                        ha="center", fontsize=6.5, color=style.INK2)
        ax.add_patch(Rectangle((7.0, y), 0.22, 0.7, lw=0, color=style.ORANGE if k != 1 else "#fbd3bf"))
    ax.text(7.11, ys[0] + 1.05, "sign", ha="center", fontsize=6.5, color=style.INK2)
    ax.text(0.0, 1.55, "gene j acts on gene i with strength\n±(shared cis–trans bits); the control bit\nsets the sign. Iterate to the attractor.",
            fontsize=6, color=style.INK2, va="center")
    ax.add_patch(FancyArrowPatch((7.4, 5.95), (8.3, 5.95), arrowstyle="-|>", mutation_scale=7,
                                 color=style.INK2, lw=0.8))
    states, target = "1100", "1101"
    for i, (s, t) in enumerate(zip(states, target)):
        ax.add_patch(Rectangle((8.45 + i * 0.36, 6.3), 0.32, 0.5, lw=0,
                               color=style.BLUE if s == "1" else "#dbe8f8"))
        ax.add_patch(Rectangle((8.45 + i * 0.36, 5.1), 0.32, 0.5, lw=0,
                               color=style.GRAY if t == "1" else style.GRID))
    ax.text(9.15, 7.05, "attractor", ha="center", fontsize=6, color=style.INK2)
    ax.text(9.15, 4.65, "target", ha="center", fontsize=6, color=style.INK2)
    ax.text(9.15, 3.6, "d = mismatches\n$w = e^{-d^{p}/s}$", ha="center", va="center", fontsize=6.5)


def main():
    arms = parse(SRC)
    grn = arms["v2 GRN, exp(-sqrt(d)/5)"]
    nog = arms["v2 no GRN, exp(-sqrt(d)/5)"]
    post = arms["v2 GRN, exp(-sqrt(d)/5), 3000 generations past 0.95"]
    nog2k = arms["v2 no GRN, exp(-sqrt(d)/5), N 2000"]
    site = arms["v2 no GRN, exp(-sqrt(d)/5), same mutation rate per site (mu/60), 3000 generations past 0.95"]
    nb = arms["v2 GRN, exp(-sqrt(d)/5), 3000 generations past 0.95, neighbourhood vs neutral-walk null"]
    # the per-site runs continue 3000 generations past 0.95: subtract them for the time to 0.95
    site_t = [dict(r, med=r["med"] - 3000, lo=r["lo"] - 3000, hi=r["hi"] - 3000) for r in site]

    fig = plt.figure(figsize=(style.WIDTH_FULL, 62 * style.MM))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1, 1], wspace=0.42)
    ax = fig.add_subplot(gs[0])
    schematic(ax)
    style.panel_label(ax, "A", x=-0.02)

    # B: time to endpoints
    ax = fig.add_subplot(gs[1])
    cap = 100000
    for rows, col, name in ((grn, style.BLUE, "network"), (nog, style.ORANGE, "no network"),
                            (site_t, style.AQUA, "no network, per site")):
        mu = [r["mu"] for r in rows]
        med = [min(r["med"], cap) for r in rows]
        ax.fill_between(mu, [r["lo"] for r in rows], [min(r["hi"], cap) for r in rows],
                        color=col, alpha=0.15, lw=0)
        ax.plot(mu, med, color=col, marker=style.MARKERS[col], ms=3.5)
        ax.plot(mu, [r["opt"] for r in rows], color=col, marker=style.MARKERS[col], ms=3.5,
                mfc="white", ls="--", lw=1.0)
    ax.set_yscale("log")
    ax.set_ylim(15, 2e5)
    ax.axhline(cap, color=style.GRAY_LIGHT, lw=0.6)
    ax.text(0.0505, cap * 1.12, "run cap", fontsize=5.5, color=style.INK2, va="bottom")
    ax.text(0.0985, 2400, "network", color=style.INK, fontsize=6, ha="right", va="bottom")
    ax.text(0.0700, 330, "no network,\nmean w ≥ 0.95", color=style.INK, fontsize=6, ha="right")
    ax.text(0.1, 68, "no network, >½ optimal", color=style.INK, fontsize=6, ha="right", va="top")
    ax.text(0.0985, 560, "no network, μ/60", color=style.INK, fontsize=6, ha="right", va="top")
    ax.set_xlabel("mutation rate μ (per genome)")
    ax.set_ylabel("generations (median, IQR)")
    from matplotlib.lines import Line2D
    ax.legend([Line2D([], [], color=style.GRAY, lw=1.2), Line2D([], [], color=style.GRAY, lw=1.0, ls="--")],
              ["mean fitness ≥ 0.95", ">½ population optimal"], loc="upper left",
              bbox_to_anchor=(0.0, 0.9), handlelength=2)
    style.panel_label(ax, "B")

    # C: load at mutation-selection balance, log scale
    ax = fig.add_subplot(gs[2])
    xs = [0.05 + i * 0.001 for i in range(51)]
    ax.plot(xs, [1 - math.exp(-x) for x in xs], color=style.GRAY, lw=1.0, ls="--")
    ax.text(0.0505, 0.125, "$1-e^{-μ}$: every mutation harmful", fontsize=5.8, color=style.INK2, va="bottom")
    for rows, mfc, lab, dx in ((nog, style.ORANGE, "N 500", -0.0012), (nog2k, "white", "N 2000", 0.0012)):
        pts = [(r["mu"] + dx, 1 - r["capfit"]) for r in rows if r["capfit"] is not None]
        ax.plot(*zip(*pts), ls="none", marker=style.MARKERS[style.ORANGE], ms=4, color=style.ORANGE,
                mfc=mfc, label=f"no network, {lab}")
    ax.plot([r["mu"] for r in site], [1 - r["postfit"] for r in site], color=style.AQUA,
            marker=style.MARKERS[style.AQUA], ms=3.5, label="no network, μ/60 (per site)")
    ax.plot([r["mu"] for r in post], [1 - r["postfit"] for r in post], color=style.BLUE,
            marker=style.MARKERS[style.BLUE], ms=3.5, label="network, evolved")
    # predicted load of a network genotype drawn at random from its optimum plateau: mu x harmful share
    ax.plot([r["mu"] for r in nb], [r["mu"] * r["null_worse"] for r in nb], color=style.GRAY, lw=1.0, ls=":",
            label="network, random on plateau\n(μ × harmful share, predicted)")
    ax.set_yscale("log")
    ax.set_ylim(1.5e-4, 0.3)
    ax.legend(loc="center left", bbox_to_anchor=(0.0, 0.5), handletextpad=0.3, borderaxespad=0.2, fontsize=5.5)
    ax.set_xlabel("mutation rate μ (per genome)")
    ax.set_ylabel("load, 1 − mean fitness at balance")
    style.panel_label(ax, "C")
    style.save(fig, "fig1")


if __name__ == "__main__":
    main()
