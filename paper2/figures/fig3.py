"""Figure 3. Equal fitness is not equal: selection on neighbourhoods at equilibrium (section 2.3; H4, H5).

A: neutrality of the population's genotypes against N*U, with the neutral-walk null and the
   parameter-free large-N prediction (0.992 for NU >= 10).
B: mutational load 1 - mean fitness, observed against predicted (no free parameter).
C: two-place model (equal counts; mild vs severe neighbours): P(mild place wins), simulated vs predicted.

Data: results/idea1eq/analysis.txt (experiments/analyze_idea1eq.py) and theory/check_twoplace.out
(theory/check_twoplace.py). Usage: python -I fig3.py [analysis.txt] [check_twoplace.out]
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
EQ = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "results/idea1eq/analysis.txt")
TP = sys.argv[2] if len(sys.argv) > 2 else os.path.join(ROOT, "theory/check_twoplace.out")
PRED_NU = 0.992  # header of results/idea1eq/analysis.txt: P1 prediction for NU >= 10, clonal
VS = re.compile(r"([\d.]+)\(([\d.]+)\)")


def read_eq(path):
    rows, cols = [], None
    for line in open(path):
        if line.startswith("N\tmu"):
            cols = line.rstrip("\n").split("\t")
            continue
        if cols is None or not line.strip():
            if rows:
                break
            continue
        f = dict(zip(cols, line.rstrip("\n").split("\t")))
        r = {"N": int(f["N"]), "NU": float(f["NU"]), "recomb": f["recomb"],
             "pred_fit": float(f["pred_fit"])}
        for k in ("mean_fit", "neigh_neutral", "null_neutral", "dnu"):
            v, se = VS.match(f[k]).groups()
            r[k], r[k + "_se"] = float(v), float(se)
        rows.append(r)
    return rows


def read_twoplace(path):
    rows = []
    multiplicative = False
    for line in open(path):
        if line.startswith("multiplicative"):
            multiplicative = True
        p = line.split()
        if len(p) >= 12 and p[0].isdigit():
            lo, hi = [float(x) for x in re.findall(r"[-\d.]+", line.split("[")[1].split("]")[0])]
            rows.append(dict(N=int(p[0]), u=float(p[1]), r=float(p[2]), sA=float(p[3]), sB=float(p[4]),
                             pred=float(p[8]), sim=float(p[9]), lo=lo, hi=hi, mult=multiplicative))
    return rows


def main():
    eq = read_eq(EQ)
    tp = [r for r in read_twoplace(TP) if not r["mult"] and r["sA"] != r["sB"]]

    fig, axs = plt.subplots(1, 3, figsize=(style.WIDTH_FULL, 60 * style.MM),
                            gridspec_kw={"wspace": 0.45})
    col = {"none": style.BLUE, "crossover": style.ORANGE}
    lab = {"none": "clonal", "crossover": "crossover"}

    # A
    ax = axs[0]
    nulls = sorted(eq, key=lambda r: r["NU"])
    nmin = min(r["null_neutral"] - 2 * r["null_neutral_se"] for r in eq)
    nmax = max(r["null_neutral"] + 2 * r["null_neutral_se"] for r in eq)
    ax.axhspan(nmin, nmax, color=style.GRAY_LIGHT, alpha=0.5, lw=0)
    ax.text(0.085, (nmin + nmax) / 2, "neutral-walk null", fontsize=6, color=style.INK2, va="center")
    ax.plot([10, 100], [PRED_NU] * 2, color=style.GRAY, ls="--", lw=1.0)
    ax.text(8.5, PRED_NU, "prediction", fontsize=6, color=style.INK2, ha="right", va="center")
    for rec in ("none", "crossover"):
        for N, mfc, ls in ((500, None, "-"), (50, "white", ":")):
            rs = sorted([r for r in eq if r["recomb"] == rec and r["N"] == N], key=lambda r: r["NU"])
            off = 1.06 if rec == "crossover" else 1 / 1.06
            ax.errorbar([r["NU"] * off for r in rs], [r["neigh_neutral"] for r in rs],
                        yerr=[2 * r["neigh_neutral_se"] for r in rs], color=col[rec], ls=ls, lw=1.0,
                        marker=style.MARKERS[col[rec]], ms=3.5, mfc=mfc or col[rec], capsize=0,
                        elinewidth=0.7, label=f"{lab[rec]}, N {N}")
    ax.set_xscale("log")
    ax.set_xlabel("NU (mutations per generation in the population)")
    ax.set_ylabel("neutrality ν of population genotypes")
    ax.set_ylim(0.95, 0.997)
    handles, labels = ax.get_legend_handles_labels()
    style.panel_label(ax, "A")
    del nulls

    # B
    ax = axs[1]
    lim = (1e-5, 3e-2)
    ax.plot(lim, lim, color=style.GRAY, lw=0.8, ls="--")
    for rec in ("none", "crossover"):
        for N, mfc in ((500, None), (50, "white")):
            rs = [r for r in eq if r["recomb"] == rec and r["N"] == N]
            ax.errorbar([1 - r["pred_fit"] for r in rs], [1 - r["mean_fit"] for r in rs],
                        yerr=[[min(2 * r["mean_fit_se"], 1 - r["mean_fit"] - 1.1e-5) for r in rs], [2 * r["mean_fit_se"] for r in rs]], ls="none", color=col[rec],
                        marker=style.MARKERS[col[rec]], ms=3.5, mfc=mfc or col[rec], elinewidth=0.7)
    ax.text(1.4e-5, 1.4e-2, "open symbols (N 50) lie above:\ndrift load is not in the theory",
            fontsize=5.8, color=style.INK2, va="top")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*lim)
    ax.set_ylim(*lim)
    ax.set_xlabel("predicted load 1 − w̄ (no free parameter)")
    ax.set_ylabel("observed load 1 − w̄ (mean ± 2 SE)")
    fig.legend(handles, labels, loc="lower left", bbox_to_anchor=(0.08, 0.93), ncol=4, handlelength=2.2, columnspacing=1.6)
    style.panel_label(ax, "B")

    # C
    ax = axs[2]
    ax.plot((0.45, 1.02), (0.45, 1.02), color=style.GRAY, lw=0.8, ls="--")
    for r_, c, name in ((0.0, style.BLUE, "clonal"), (0.5, style.ORANGE, "recombination r 0.5")):
        rs = [r for r in tp if r["r"] == r_]
        ax.errorbar([r["pred"] for r in rs], [r["sim"] for r in rs],
                    yerr=[[r["sim"] - r["lo"] for r in rs], [r["hi"] - r["sim"] for r in rs]],
                    ls="none", color=c, marker=style.MARKERS[c], ms=3.5, elinewidth=0.7, label=name)
    miss = [r for r in tp if r["r"] == 0 and r["u"] == 0.1 and r["N"] == 300][0]
    ax.annotate("N 300, U 0.1, clonal:\nvariance cost not computed", xy=(miss["pred"], miss["sim"]),
                xytext=(0.47, 0.9), fontsize=5.8, color=style.INK2,
                arrowprops=dict(arrowstyle="-", color=style.GRAY, lw=0.6))
    ax.set_xlim(0.45, 1.02)
    ax.set_ylim(0.45, 1.02)
    ax.set_xlabel("predicted P(milder place wins)")
    ax.set_ylabel("simulated P (95% CI, 400 reps)")
    ax.legend(loc="lower right")
    style.panel_label(ax, "C")
    style.save(fig, "fig3")


if __name__ == "__main__":
    main()
