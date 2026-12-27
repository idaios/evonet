#!/usr/bin/env python3
"""Figure 5: fitness transmission predicts who wins (manuscript section 2.5, H7).

A  One deleterious allele under recombination (Proposition 8): long-term contribution of a
   class-1 carrier relative to class 0, v1/v0, predicted a(1-q)/(1-aq), q = 1 - r/2 (nothing
   fitted), against observed. r-sweep runs (theory/math/scripts/idea2_rsweep.py; mu 2,
   N 1000, 3 runs per row). Error bars: sd over runs (as in theory.md).
B  Transmission grid, class-1 individuals: mean contribution after 100 generations, observed
   (95% t-CI over 10 runs) vs the class-level formula (DT)^100 1 and the genotype-level spine
   formula (Feynman-Kac, normalised to population mean 1; idea2_fk_analyse.py).
C  Conflict pairs of equally fit networks (compete.py): share of network M (higher
   one-generation transmission, more but milder harmful mutations) over time. Observed =
   pedigree contribution c_t of the initial 500 M founders in the 100-generation
   competitions (fight*.lineage.tsv); predicted = Theorem 5 with each network grown alone
   (alone*.stats.tsv), as in compete_timecourse.py.
D  All 16 pairs at t = 100: observed vs predicted share.

Reads results/transmission, results/compete and scratch outputs of the theory scripts
(rsweep runs, fk spine tables) -- see the paths below.
"""
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "experiments"))
sys.path.insert(0, os.path.join(ROOT, "theory", "math", "scripts"))

import numpy as np  # noqa: E402
from scipy.stats import t as tdist  # noqa: E402

import style  # noqa: E402
from analyze_transmission import ci  # noqa: E402
from compete import column  # noqa: E402
from idea2_fk_analyse import observed, trans  # noqa: E402
import idea2_rsweep  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402

ROOT5 = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
SCR = os.environ.get("FIG5_DATA", os.path.join(ROOT5, "results/theory_idea2"))   # theory-script outputs (theory/math/scripts)
TRANS = os.path.join(ROOT, "results", "transmission")
COMP = os.path.join(ROOT, "results", "compete")
NC = 11


# ---------------------------------------------------------------- A: r sweep
def panel_a_data():
    rows = []
    for r, mode in idea2_rsweep.RS:
        if r == "0":
            continue
        pres = sorted(glob.glob(f"{SCR}/rsweep/r{r}_{mode}_*.lineage.tsv"))
        x = np.array([idea2_rsweep.summarise(p[:-len(".lineage.tsv")]) for p in pres])
        rat = x[:, 1] / x[:, 0]
        a = x[:, 2].mean()
        q = 1 - float(r) / 2
        rows.append(dict(r=float(r), mode=mode, n=len(pres), obs=rat.mean(), sd=rat.std(),
                         pred=a * (1 - q) / (1 - a * q)))
    return rows


# ---------------------------------------------------- B: transmission grid, class 1
CONDS = ["N1000_mu2_none", "N1000_mu0.5_none", "N1000_mu2_free", "N1000_mu2_crossover",
         "N1000_mu0.5_free", "N1000_mu0.5_crossover"]


def panel_b_data(k=100):
    """Same aggregation as idea2_fk_analyse.main, class 1, lag k."""
    j = [1, 2, 5, 10, 20, 50, 100].index(k)
    out = []
    for cond in CONDS:
        files = sorted(glob.glob(f"{SCR}/fk/{cond}_rep*.tsv"))
        obs, lump, fkn = [], [], []
        for fpath in files:
            rep = fpath.split("_")[-1][:-4]
            T, rel, occ = trans(f"{TRANS}/{cond}/{rep}.trans.tsv")
            DT = rel[:, None] * T
            v = np.ones(NC)
            for _ in range(k):
                v = DT @ v
            x = np.loadtxt(fpath, skiprows=2)
            cls = x[:, 1].astype(int)
            C = x[:, 3 + NC:]
            mean_all = sum(occ[a] * C[cls == a].mean(0) for a in range(NC) if np.any(cls == a)) / \
                sum(occ[a] for a in range(NC) if np.any(cls == a))
            o = observed(f"{TRANS}/{cond}/{rep}.lineage.tsv")
            if np.sum(cls == 1) < 3 or o[1] is None:
                continue
            obs.append(o[1][j]); lump.append(v[1]); fkn.append(C[cls == 1, j].mean() / mean_all[j])
        m, h = ci(obs)
        out.append(dict(cond=cond, n=len(obs), obs=m, ci=h, lump=np.mean(lump), spine=np.mean(fkn)))
    return out


# ------------------------------------------------------------- C, D: competitions
TIMES = [1, 2, 5, 10, 20, 50, 100]
K, N, R, REPS = 100, 1000, 10, 20


def lines(path):
    with open(path) as f:
        return [l.strip() for l in f if l.strip()]


def compete_data():
    cand = lines(f"{COMP}/cands.txt")
    summ = [l.rstrip("\n").split("\t") for l in open(f"{COMP}/summary.tsv")][1:]
    pairs_fk = json.load(open(f"{SCR}/pairs.json"))
    hf = open(f"{SCR}/fk_compete.tsv").readline().rstrip("\n").split("\t")
    fk = {int(r[0]): r for r in np.loadtxt(f"{SCR}/fk_compete.tsv", skiprows=1, ndmin=2)}
    res = []
    for q, row in enumerate(summ):
        g = lines(f"{COMP}/fight{q}_0.init")
        i, jj = cand.index(g[0]), cand.index(g[-1])
        assert [i, jj] == pairs_fk[q], (q, i, jj, pairs_fk[q])
        w = [np.mean([column(f"{COMP}/alone{x}_{r}.stats.tsv", "mean_fitness") for r in range(R)], axis=0)
             for x in (i, jj)]
        tt = np.arange(0, K + 1)
        pred = np.array([1 / (1 + np.exp(-np.log(w[0][:t] / w[1][:t]).sum())) for t in tt])
        obs = np.zeros((REPS, len(TIMES)))
        for r in range(REPS):
            p = f"{COMP}/fight{q}_{r}.lineage.tsv"
            for k, t in enumerate(TIMES):
                obs[r, k] = column(p, f"c{t}")[:N // 2].sum() / N
        fks = np.array([fk[i][hf.index(f"c{t}")] / (fk[i][hf.index(f"c{t}")] + fk[jj][hf.index(f"c{t}")])
                        for t in TIMES])
        res.append(dict(kind=row[0], pred=pred, obs=obs, fk=fks, summ_share=float(row[7]),
                        summ_pred=float(row[9])))
    return res


def main():
    A = panel_a_data()
    B = panel_b_data()
    P = compete_data()
    conf = [p for p in P if p["kind"] == "conflict"]
    rob = [p for p in P if p["kind"] == "robust"]

    # ---------------- print every plotted number
    print("A. one deleterious allele: r mode n obs(sd) pred")
    for d in A:
        print(f"   {d['r']:<5} {d['mode']:9s} {d['n']}  {d['obs']:.3f} ({d['sd']:.3f})  {d['pred']:.3f}")
    print("B. class 1, c100: cond n obs+-CI class-level spine")
    for d in B:
        print(f"   {d['cond']:22s} {d['n']}  {d['obs']:.3f}+-{d['ci']:.3f}  {d['lump']:.3f}  {d['spine']:.3f}")
    print("C. conflict pairs, mean share of M: t obs pred(alone) spine(FK)")
    pm = np.mean([p["pred"] for p in conf], 0)
    om = np.array([p["obs"].mean(0) for p in conf])
    fm = np.array([p["fk"] for p in conf])
    for k, t in enumerate(TIMES):
        print(f"   t={t:3d}  {om[:, k].mean():.3f}  {pm[t]:.3f}  {fm[:, k].mean():.3f}")
    o100 = np.array([p["obs"][:, -1].mean() for p in P])
    p100 = np.array([p["pred"][K] for p in P])
    f100 = np.array([p["fk"][-1] for p in P])
    assert np.allclose(o100, [p["summ_share"] for p in P]) and np.allclose(p100, [p["summ_pred"] for p in P])
    ci_ = np.array([2.09 * p["obs"][:, -1].std(ddof=1) / np.sqrt(REPS) for p in P])   # as compete.py
    ic = [q for q, p in enumerate(P) if p["kind"] == "conflict"]
    print("D. t=100 correlations: alone-runs 16 pairs %.3f, conflict %.3f; FK spine 16 pairs %.3f, conflict %.3f"
          % (np.corrcoef(o100, p100)[0, 1], np.corrcoef(o100[ic], p100[ic])[0, 1],
             np.corrcoef(o100, f100)[0, 1], np.corrcoef(o100[ic], f100[ic])[0, 1]))

    # ---------------- figure (axes placed in mm)
    W, H = style.WIDTH_FULL / style.MM, 60.0
    fig = plt.figure(figsize=(W * style.MM, H * style.MM))
    bot, hgt = 10.0, 40.0

    def axes_mm(x0, w):
        return fig.add_axes([x0 / W, bot / H, w / W, hgt / H])

    def letter(ax, x0, s):
        fig.text(x0 / W, (bot + hgt + 4.5) / H, s, fontsize=9, fontweight="bold", va="bottom", ha="left")

    # A: one deleterious allele (Proposition 8)
    ax = axes_mm(11, 33)
    ax.plot([0, 0.8], [0, 0.8], color=style.GRAY, lw=0.7, zorder=1)
    for mode, col in (("free", style.BLUE), ("crossover", style.ORANGE)):
        d = [x for x in A if x["mode"] == mode]
        ax.errorbar([x["pred"] for x in d], [x["obs"] for x in d], yerr=[x["sd"] for x in d],
                    fmt=style.MARKERS[col], color=col, mfc=col if mode == "free" else "white", mew=0.8,
                    ms=3.4 if mode == "free" else 4.2, elinewidth=0.7, capsize=0, label=mode, zorder=3)
    for x in A:
        if x["mode"] == "free":
            ax.annotate(f"r = {x['r']:g}", (x["pred"], x["obs"]), xytext=(-5, 3), textcoords="offset points",
                        fontsize=6, color=style.INK2, ha="right", va="bottom")
    ax.set_xlim(0, 0.8); ax.set_ylim(0, 0.8)
    ax.set_xticks([0, 0.4, 0.8]); ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8])
    ax.set_xlabel("Predicted $v_1/v_0$ (no fit)")
    ax.set_ylabel("Observed $v_1/v_0$ (± sd, 3 runs)")
    ax.set_title("One harmful allele", loc="left")
    ax.legend(loc="lower right", handletextpad=0.2, borderaxespad=0.1, title="recombination",
              title_fontsize=6.5, alignment="left")
    letter(ax, 1, "A")

    # B: class 1 after 100 generations, one row per condition
    ax = axes_mm(52, 34)
    lab = {"none": "clonal", "free": "free rec.", "crossover": "crossover"}
    ys = np.arange(len(B))[::-1]
    for y, d in zip(ys, B):
        _, mu, rec = d["cond"].split("_")
        ax.plot([d["spine"], d["lump"]], [y, y], color=style.GRAY_LIGHT, lw=0.7, zorder=1)
        ax.plot(d["lump"], y, "s", mfc="white", mec=style.GRAY, mew=0.8, ms=3.6, zorder=3)
        ax.plot(d["spine"], y, "^", color=style.BLUE, ms=3.8, zorder=3)
        ax.errorbar(d["obs"], y, xerr=d["ci"], fmt="o", color=style.INK, mfc="none", mew=0.8, ms=3.4,
                    elinewidth=0.7, capsize=0, zorder=4)
        ax.text(0.005, y + 0.28, f"μ {mu[2:]}, {lab[rec]}", fontsize=6, color=style.INK2, va="bottom", ha="left")
    ax.set_yticks([])
    ax.grid(axis="y", visible=False)
    ax.spines["left"].set_visible(False)
    ax.set_ylim(-0.6, len(B) - 0.1)
    ax.set_xlim(0, 0.65)
    ax.set_xticks([0, 0.2, 0.4, 0.6])
    ax.set_xlabel("Class-1 contribution, 100 gen.")
    ax.set_title("Class vs genotype level", loc="left")
    h = [plt.Line2D([], [], marker="o", color=style.INK, mfc="none", mew=0.8, ls="none", ms=3.4),
         plt.Line2D([], [], marker="^", color=style.BLUE, ls="none", ms=3.8),
         plt.Line2D([], [], marker="s", mfc="white", mec=style.GRAY, mew=0.8, ls="none", ms=3.6)]
    ax.legend(h, ["observed", "spine", "class level"], loc="upper right",
              handletextpad=0.2, borderaxespad=0.1, labelspacing=0.3)
    letter(ax, 47, "B")

    # C: time course, conflicting pairs
    ax = axes_mm(98, 40)
    tt = np.arange(K + 1)
    for p in conf:
        ax.plot(tt[1:], p["pred"][1:], color=style.GRAY_LIGHT, lw=0.7, zorder=1)
        ax.plot(TIMES, p["obs"].mean(0), "o", mfc="none", mec=style.GRAY, mew=0.5, ms=2.2, zorder=2)
    ax.plot(tt[1:], pm[1:], color=style.BLUE, lw=1.2, zorder=3)
    # 95% CI of the mean over the 8 pairs from competition-to-competition noise (pairs fixed)
    hw = np.array([1.96 * np.sqrt(np.sum([p["obs"][:, k].var(ddof=1) / REPS for p in conf])) / len(conf)
                   for k in range(len(TIMES))])
    ax.errorbar(TIMES, om.mean(0), yerr=hw, fmt="o", color=style.BLUE, mfc="white", mew=0.9, ms=3.4,
                elinewidth=0.7, capsize=0, zorder=4)
    ax.axhline(0.5, color=style.GRAY, lw=0.6, ls=(0, (2, 2)), zorder=0)
    ax.set_xlim(0, 103); ax.set_ylim(0, 0.65)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("Generations of competition")
    ax.set_ylabel("Share of the milder network")
    ax.set_title("Conflicting pairs, mean of 8", loc="left")
    h = [plt.Line2D([], [], color=style.BLUE, lw=1.2),
         plt.Line2D([], [], marker="o", color=style.BLUE, mfc="white", mew=0.9, ms=3.4, ls="none")]
    ax.legend(h, ["predicted", "observed (95% CI)"], loc="upper right",
              bbox_to_anchor=(1.0, 0.86), handletextpad=0.3, borderaxespad=0.1, labelspacing=0.3,
              handlelength=1.6)
    ax.text(72, max(p["pred"][72] for p in conf) + 0.012, "single pairs", fontsize=6,
            color=style.GRAY, ha="center", va="bottom")
    letter(ax, 89, "C")

    # D: t = 100, all 16 pairs
    ax = axes_mm(148, 32)
    ax.plot([0, 1], [0, 1], color=style.GRAY, lw=0.7, zorder=1)
    ic_set = set(ic)
    for idx, col, name in ((ic, style.BLUE, "conflicting"),
                           ([q for q in range(len(P)) if q not in ic_set], style.ORANGE, "concordant")):
        ax.errorbar(p100[idx], o100[idx], yerr=ci_[idx], fmt=style.MARKERS[col], color=col,
                    mfc=col if name == "conflicting" else "white", mew=0.8,
                    ms=3.2 if name == "conflicting" else 4.0, elinewidth=0.7, capsize=0, label=name, zorder=3)
    ax.text(0.98, 0.04, f"r = {np.corrcoef(o100, p100)[0, 1]:.3f} (16 pairs)\n"
            f"r = {np.corrcoef(o100[ic], p100[ic])[0, 1]:.3f} (conflicting)",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6, color=style.INK)
    ax.set_xlim(-0.03, 1.03); ax.set_ylim(-0.03, 1.03)
    ax.set_xticks([0, 0.5, 1]); ax.set_yticks([0, 0.5, 1])
    ax.set_xlabel("Predicted share, t = 100")
    ax.set_ylabel("Observed share (95% CI)")
    ax.set_title("All pairs, t = 100", loc="left")
    ax.legend(loc="upper left", handletextpad=0.2, borderaxespad=0.1, labelspacing=0.3)
    letter(ax, 140, "D")

    style.save(fig, "fig5")




if __name__ == "__main__":
    main()
