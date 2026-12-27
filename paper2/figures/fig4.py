"""Figure 4: adapting populations -- survivors have fewer exits (manuscript 2.4, H6).

Data: results/phase/ (experiments/run_grid.py --design phase): 18 shifting-target conditions
(N 100/1000 x mu 0.005/0.05/0.5 x recombination none/crossover/free), 20 runs each, stats every
25 generations, target shifted every 250 generations, burn-in 1000 generations.

Statistic (reproduces experiments/analyze_phase.R):
  per stats line, population minus null (neutral walk on the same genotype) in P(better mutant)
  (neigh_better - null_better) and in two-step staged routes (neigh2_staged - null2_staged);
  per run, mean within each phase bin (phase = generation mod 250 + 1, 10 bins);
  per condition (A, B): per-run mean over the 10 phase bins, mean and 95% t-interval over the
  20 runs, one-sample t-test, Benjamini-Hochberg over the 18 conditions;
  per condition x phase (C): mean and 95% t-interval over runs, BH over all 180 intervals.
"""
import glob
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
PHASE = os.path.join(ROOT, "results", "phase")
BURNIN, TSH = 1000, 250
SCALE = 1e3  # plot in units of 10^-3
RECOMB = [("none", style.BLUE), ("crossover", style.ORANGE), ("free", style.AQUA)]


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


def ci(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    m, n = x.mean(), len(x)
    h = stats.t.ppf(0.975, n - 1) * x.std(ddof=1) / np.sqrt(n)
    p = stats.ttest_1samp(x, 0).pvalue
    return m, m - h, m + h, p, n


def load():
    cond = pd.read_csv(os.path.join(PHASE, "conditions.tsv"), sep="\t")
    cond = cond[cond.env == "shifting"]
    rows = []
    for _, c in cond.iterrows():
        files = sorted(glob.glob(os.path.join(PHASE, c.condition, "rep*.stats.tsv")))
        for f in files:
            d = pd.read_csv(f, sep="\t", na_values="NA")
            d = d[d.generation >= BURNIN].copy()
            d["phase"] = d.generation % TSH + 1
            d["d1"] = d.neigh_better - d.null_better
            d["d2"] = d.neigh2_staged - d.null2_staged
            g = d.groupby("phase")[["d1", "d2"]].mean().reset_index()
            g["condition"], g["rep"] = c.condition, os.path.basename(f)
            g["N"], g["mu"], g["Nmu"], g["recomb"] = c.N, c.mu, c.Nmu, c.recomb
            rows.append(g)
    return pd.concat(rows, ignore_index=True)


def per_condition(r, k):
    runs = r.groupby(["condition", "rep", "N", "mu", "Nmu", "recomb"])[k].mean().reset_index()
    out = []
    for key, s in runs.groupby(["condition", "N", "mu", "Nmu", "recomb"]):
        m, lo, hi, p, n = ci(s[k])
        out.append(dict(zip(["condition", "N", "mu", "Nmu", "recomb"], key),
                        mean=m, lo=lo, hi=hi, p=p, n=n))
    out = pd.DataFrame(out)
    out["q"] = bh(out.p)
    return out


def per_phase(r, k):
    out = []
    for key, s in r.groupby(["condition", "N", "mu", "recomb", "phase"]):
        m, lo, hi, p, n = ci(s[k])
        out.append(dict(zip(["condition", "N", "mu", "recomb", "phase"], key),
                        mean=m, lo=lo, hi=hi, p=p, n=n))
    out = pd.DataFrame(out)
    out["q"] = bh(out.p)
    return out


# x layout for A/B: (N, mu) slots grouped by N*mu
SLOTS = [(100, 0.005), (100, 0.05), (1000, 0.005), (100, 0.5), (1000, 0.05), (1000, 0.5)]
XPOS = [0.0, 1.25, 2.15, 3.4, 4.3, 5.55]
GROUPS = [("0.5", 0.0), ("5", 1.7), ("50", 3.85), ("500", 5.55)]
DODGE = {"none": -0.22, "crossover": 0.0, "free": 0.22}


def condition_panel(ax, s, ylabel):
    ax.axhline(0, color=style.GRAY, lw=0.8, zorder=1)
    for rc, col in RECOMB:
        for (N, mu), x0 in zip(SLOTS, XPOS):
            row = s[(s.N == N) & np.isclose(s.mu, mu) & (s.recomb == rc)]
            if row.empty:
                continue
            row = row.iloc[0]
            x = x0 + DODGE[rc]
            ax.plot([x, x], [row.lo * SCALE, row.hi * SCALE], color=col, lw=0.8, zorder=2)
            sig = row.q < 0.05
            ax.plot(x, row["mean"] * SCALE, marker=style.MARKERS[col], ms=3.8, mec=col, mew=0.9,
                    mfc=col if sig else "white", ls="none", zorder=3)
    ax.set_xticks(XPOS)
    ax.set_xticklabels([str(N) for N, _ in SLOTS])
    ax.set_xlim(-0.55, 6.1)
    ax.grid(axis="x", visible=False)
    ax.set_ylabel(ylabel)
    # second row: N*mu groups
    for lab, x in GROUPS:
        ax.text(x, -0.155, lab, transform=ax.get_xaxis_transform(), ha="center", va="top",
                fontsize=6.5, color=style.INK)
    for (_, x0), (_, x1) in zip(GROUPS[:-1], GROUPS[1:]):
        ax.axvline((x0 + x1) / 2, color=style.GRID, lw=0.6, zorder=0)
    ax.text(-0.03, -0.075, "N", transform=ax.transAxes, ha="right", va="top", fontsize=6.5,
            color=style.INK2)
    ax.text(-0.03, -0.155, "Nμ", transform=ax.transAxes, ha="right", va="top", fontsize=6.5,
            color=style.INK2)


def main():
    r = load()
    c1, c2 = per_condition(r, "d1"), per_condition(r, "d2")
    ph = per_phase(r, "d1")

    # report the numbers the figure rests on
    pd.set_option("display.width", 200)
    for name, s in [("single mutants", c1), ("two-step staged", c2)]:
        print(f"\n{name}: population - null, pooled over phases (BH over {len(s)} conditions)")
        print(s.sort_values(["Nmu", "N", "recomb"])[["condition", "Nmu", "mean", "lo", "hi", "q", "n"]]
              .to_string(index=False))
    low = c1[c1.Nmu <= 5]
    print(f"\nNmu <= 5: all negative: {(low.hi < 0).all()}; max q = {low.q.max():.3g}")
    print(f"condition x phase intervals: {len(ph)}; BH q < 0.05: {(ph.q < 0.05).sum()}")

    fig = plt.figure(figsize=(style.WIDTH_FULL, 72 * style.MM))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 0.85], wspace=0.42,
                          left=0.07, right=0.99, bottom=0.25, top=0.8)
    axA, axB, axC = (fig.add_subplot(gs[0, i]) for i in range(3))

    condition_panel(axA, c1, "P(better single mutant),\npopulation − null ($\\times 10^{-3}$)")
    condition_panel(axB, c2, "P(two-step staged route),\npopulation − null ($\\times 10^{-3}$)")
    axA.set_title("Single mutants", loc="left", fontsize=7)
    axB.set_title("Two-step routes (neutral, then fitter)", loc="left", fontsize=7)
    lo = min(c1.lo.min(), c2.lo.min()) * SCALE
    hi = max(c1.hi.max(), c2.hi.max()) * SCALE
    for ax in (axA, axB):
        ax.set_ylim(lo - 1.0, hi + 1.0)

    handles = [Line2D([], [], color=col, marker=style.MARKERS[col], ms=3.8, lw=0.8, label=rc)
               for rc, col in RECOMB]
    handles += [Line2D([], [], color=style.INK2, marker="o", ms=3.8, ls="none", label="q < 0.05 (filled)"),
                Line2D([], [], color=style.INK2, marker="o", ms=3.8, mfc="white", ls="none",
                       label="q ≥ 0.05 (open)")]
    fig.legend(handles=handles, loc="upper center", ncol=5, bbox_to_anchor=(0.5, 1.0),
               handlelength=1.6, columnspacing=1.6, borderaxespad=0.1,
               title=None)
    fig.text(0.5, 0.925, "Filled marker: population − null differs from 0, Benjamini–Hochberg q < 0.05 "
             "(A, B: over 18 conditions; C: over 180 condition × phase intervals). Bars: 95% CI over 20 runs.",
             ha="center", va="bottom", fontsize=6.0, color=style.INK2)

    # C: time course after a shift, N 1000, mu 0.005 (N*mu 5), single mutants
    N0, mu0 = 1000, 0.005
    axC.axhline(0, color=style.GRAY, lw=0.8, zorder=1)
    for rc, col in RECOMB:
        s = ph[(ph.N == N0) & np.isclose(ph.mu, mu0) & (ph.recomb == rc)].sort_values("phase")
        x = s.phase.values + {"none": -5, "crossover": 0, "free": 5}[rc]
        axC.plot(x, s["mean"] * SCALE, color=col, lw=0.9, zorder=2)
        axC.vlines(x, s.lo * SCALE, s.hi * SCALE, color=col, lw=0.7, zorder=2)
        sig = (s.q < 0.05).values
        for xi, yi, si in zip(x, s["mean"].values * SCALE, sig):
            axC.plot(xi, yi, marker=style.MARKERS[col], ms=3.4, mec=col, mew=0.9,
                     mfc=col if si else "white", ls="none", zorder=3)
    axC.set_xlabel("Generations under the current target")
    axC.set_ylabel("P(better single mutant),\npopulation − null ($\\times 10^{-3}$)")
    axC.set_title(f"After a shift (N {N0}, μ {mu0})", loc="left", fontsize=7)
    axC.set_xticks([0, 50, 100, 150, 200, 250])
    axC.set_xlim(-10, 240)

    for ax, L in zip((axA, axB, axC), "ABC"):
        style.panel_label(ax, L, x=-0.27 if L != "C" else -0.3, y=1.06)
    style.save(fig, "fig4")


if __name__ == "__main__":
    main()
