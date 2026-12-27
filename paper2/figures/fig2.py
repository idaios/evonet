"""Figure 2. The network map: neutrality, effects and epistasis (manuscript section 2.2; H2, H11).

(A) P(a single mutation changes fitness) against the length b of a regulatory region (bits incl. the
    control bit, so b - 1 binding bits), n = 10, random genotypes, control bits never mutated
    (evonet -generations 0 -neigh 400 -p_ctrl 0; the protocol of theory/theory.md section 1).
    10 independent sets (seeds) of 400 random genotypes per b, b = 3..31; mean over sets, error bars
    = 2 SE across sets. Gray: the heuristic c/(b-1), c = 0.28 (theory/theory.md: "about 0.28 over the
    middle of the range"; not fitted here).
(B) Distribution of fitness effects at the optimum (d = 0): share of deleterious single mutations that
    lose Delta d genes, exact over all 200 single mutants, weighted by the mutation operator
    (protocol of theory/math/scripts/netdyn_dfe.py): 400 random optimal genotypes against evolved optima
    (results/transmission/N1000_mu0.5_none, generation 5000, 30 random individuals per run, d = 0 only).
(C) Pairwise epistasis among harmful pairs at p = 1, all 19,900 site pairs, exact
    (protocol of theory/math/scripts/netdyn_epistasis.py, but 1000 genotypes per set instead of 40).

Every plotted number is computed here, by evonet (A) or by theory/math/scripts/netdyn_lib.py (B, C),
both reading/using the simulator's own map. Computed tables are cached (FIG2_CACHE, default scratch dir)
and printed. Run: python -I paper2/figures/fig2.py   (about 1-2 min from scratch, 4 processes max).
"""
import glob
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, NullLocator, FuncFormatter  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
EVONET = os.path.join(ROOT, "evonet")
TRANS = os.path.join(ROOT, "results", "transmission")
CACHE = os.environ.get("FIG2_CACHE", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results", "figcache", "fig2"))
os.makedirs(CACHE, exist_ok=True)
sys.path.insert(0, os.path.join(ROOT, "theory", "math", "scripts"))

C_HEURISTIC = 0.28  # theory/theory.md section 1 ("about 0.28 over the middle of the range"); not fitted

# ---------------------------------------------------------------------------------------------- A
B_VALUES = list(range(3, 32))
SEEDS = [2000 + k for k in range(10)]


def run_neigh(b, seed):
    out = os.path.join(CACHE, f"A_b{b}_s{seed}")
    if not os.path.exists(out + ".stats.tsv"):
        subprocess.run(["nice", "-n", "10", EVONET, "-n", "10", "-bits", str(b), "-N", "400",
                        "-generations", "0", "-neigh", "400", "-p_ctrl", "0", "-seed", str(seed),
                        "-out", out], check=True, stdout=subprocess.DEVNULL)
    st = pd.read_csv(out + ".stats.tsv", sep="\t")
    return b, seed, 1.0 - float(st["neigh_neutral"].iloc[-1])


def panel_a_data():
    jobs = [(b, s) for b in B_VALUES for s in SEEDS]
    with ThreadPoolExecutor(4) as ex:
        rows = list(ex.map(lambda j: run_neigh(*j), jobs))
    df = pd.DataFrame(rows, columns=["b", "seed", "p_change"])
    g = df.groupby("b")["p_change"]
    return pd.DataFrame({"mean": g.mean(), "se": g.std(ddof=1) / np.sqrt(g.count()), "sets": g.count()})


# ------------------------------------------------------------------------------------------- B, C
def evolved_sample(m_read_pop, cond, per_rep, rng, d_only_after=True):
    """Generation-5000 genotypes of one results/transmission condition (as in netdyn_dfe/_epistasis)."""
    R1, R2, D = [], [], []
    for f in sorted(glob.glob(os.path.join(TRANS, cond, "rep*.pop.tsv"))):
        P = m_read_pop(f, gen=5000)
        if d_only_after:   # netdyn_dfe.py: 30 random individuals, then keep d = 0
            idx = rng.choice(len(P["r1"]), per_rep, replace=False)
            idx = idx[P["dist"][idx] == 0]
        else:              # netdyn_epistasis.py: 4 random individuals among d = 0
            idx = rng.choice(np.nonzero(P["dist"] == 0)[0], per_rep, replace=False)
        R1.append(P["r1"][idx]); R2.append(P["r2"][idx]); D.append(P["dist"][idx])
    return np.concatenate(R1), np.concatenate(R2)


def random_optima(m, G, rng):
    got1, got2 = [], []
    while len(got1) < G:
        r1, r2 = m.random_genotypes(200_000, rng)
        _, d = m.eval(r1, r2)
        idx = np.nonzero(d == 0)[0][: G - len(got1)]
        got1 += list(r1[idx]); got2 += list(r2[idx])
    return np.array(got1), np.array(got2)


def panel_b_data():
    path = os.path.join(CACHE, "B_dfe.tsv")
    if os.path.exists(path):
        return pd.read_csv(path, sep="\t", index_col=0)
    from netdyn_lib import Model, read_pop
    m = Model()                      # n 10, bits 10, target 1100110011, p 1, s 5, p_ctrl 0.01
    w = m.site_weights()
    rng = np.random.default_rng(31)
    sets = {"random": random_optima(m, 400, rng),
            "evolved": evolved_sample(read_pop, "N1000_mu0.5_none", 30, rng)}
    rows = {}
    for name, (R1, R2) in sets.items():
        acc = np.zeros(11)
        for r1, r2 in zip(R1, R2):
            _, d1 = m.single_mutants(r1, r2)          # d0 = 0, so Delta d = d1
            acc += np.bincount(d1, weights=w, minlength=11)
        acc /= len(R1)
        rows[name] = dict(G=len(R1), neutral=acc[0], **{f"dd{k}": acc[k] for k in range(1, 11)})
    df = pd.DataFrame(rows).T
    df.to_csv(path, sep="\t")
    return df


C_SETS = [("random", "Random optima"),
          ("N1000_mu0.05_none", "Evolved, μ 0.05"),
          ("N1000_mu0.5_none", "Evolved, μ 0.5"),
          ("N1000_mu0.5_free", "Evolved, μ 0.5, rec.")]


C_PER_REP = 100  # genotypes per run (10 runs); netdyn_epistasis.py used 4, too few for a stable synergy share


def panel_c_data():
    path = os.path.join(CACHE, f"C_epistasis_{C_PER_REP}.tsv")
    if os.path.exists(path):
        return pd.read_csv(path, sep="\t", index_col=0)
    from netdyn_lib import Model, read_pop
    m = Model()
    w = m.site_weights()
    W2 = np.outer(w, w); np.fill_diagonal(W2, 0); W2 /= W2.sum()   # ordered pairs, same weight as netdyn
    rng = np.random.default_rng(41)
    rows = {}
    for key, _ in C_SETS:
        if key == "random":
            R1, R2 = random_optima(m, C_PER_REP * 10, rng)
        else:
            R1, R2 = evolved_sample(read_pop, key, C_PER_REP, rng, d_only_after=False)
        a = np.zeros((len(R1), 4))
        for g, (r1, r2) in enumerate(zip(R1, R2)):
            _, d1 = m.single_mutants(r1, r2)
            _, dd = m.double_mutants(r1, r2)
            e = dd - d1[:, None] - d1[None, :]             # d0 = 0; e > 0 synergistic, e < 0 antagonistic
            bb = (d1[:, None] > 0) & (d1[None, :] > 0)
            a[g] = [W2[bb].sum(), W2[bb & (e > 0)].sum(), W2[bb & (e == 0)].sum(), W2[bb & (e < 0)].sum()]
        t = a.mean(0)
        # bootstrap over genotypes: 95% interval of the synergistic share
        bs = a[rng.integers(0, len(a), (2000, len(a)))].mean(1)
        lo, hi = np.percentile(bs[:, 1] / bs[:, 0], [2.5, 97.5])
        rows[key] = dict(G=len(R1), P_both_del=t[0], syn=t[1] / t[0], add=t[2] / t[0], ant=t[3] / t[0],
                         syn_lo=lo, syn_hi=hi, n_geno_with_dd=int((a[:, 0] > 0).sum()))
    df = pd.DataFrame(rows).T
    df.to_csv(path, sep="\t")
    return df


# ------------------------------------------------------------------------------------------- plot
def main():
    A, B, C = panel_a_data(), panel_b_data(), panel_c_data()
    pd.set_option("display.width", 160)
    print("A: P(fitness changes) by b\n", A.round(4).to_string())
    print("B: single-mutation Delta d spectrum at d = 0\n", B.round(5).to_string())
    print("C: epistasis among harmful pairs\n", C.round(4).to_string())

    fig = plt.figure(figsize=(style.WIDTH_FULL, 62 * style.MM))
    axA = fig.add_axes([0.065, 0.2, 0.25, 0.7])
    axB = fig.add_axes([0.395, 0.2, 0.25, 0.7])
    axC = fig.add_axes([0.80, 0.2, 0.19, 0.62])

    # ---- A
    b = A.index.values.astype(float)
    bb = np.linspace(3, 31, 200)
    axA.plot(bb, C_HEURISTIC / (bb - 1), color=style.GRAY, lw=1.0, ls="--", zorder=1)
    axA.errorbar(b, A["mean"], yerr=2 * A["se"], color=style.BLUE, marker="o", ms=2.6, lw=1.0,
                 elinewidth=0.6, capsize=0, zorder=2)
    axA.set_xscale("log"); axA.set_yscale("log")
    axA.xaxis.set_major_locator(FixedLocator([3, 5, 10, 20, 30]))
    axA.xaxis.set_minor_locator(NullLocator())
    axA.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    axA.yaxis.set_major_locator(FixedLocator([0.01, 0.02, 0.05, 0.1]))
    axA.yaxis.set_minor_locator(NullLocator())
    axA.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    axA.set_xlim(2.8, 33); axA.set_ylim(0.009, 0.15)
    axA.set_xlabel("Region length b (bits, incl. control bit)")
    axA.set_ylabel("P(single mutation changes fitness)")
    axA.text(0.97, 0.97, "random genotypes, n = 10\n10 × 400 per b, ±2 SE",
             transform=axA.transAxes, ha="right", va="top", fontsize=6, color=style.INK2)
    axA.annotate("0.28/(b−1)\nheuristic, not fitted", xy=(6.5, C_HEURISTIC / 5.5),
                 xytext=(3.1, 0.016), fontsize=6, color=style.INK2,
                 arrowprops=dict(arrowstyle="-", color=style.GRAY_LIGHT, lw=0.6))
    style.panel_label(axA, "A")

    # ---- B
    ks = np.arange(1, 7)
    for name in ("random", "evolved"):
        tail = B.loc[name, [f"dd{k}" for k in range(7, 11)]].astype(float).sum()
        assert tail == 0, f"{name}: Delta d > 6 present ({tail}); extend the x range"
    width = 0.38
    spec = [("random", style.GRAY, -width / 2, "Random optima"),
            ("evolved", style.BLUE, width / 2, "Evolved optima, μ 0.5")]
    for name, col, dx, lab in spec:
        row = B.loc[name]
        pdel = 1 - float(row["neutral"])
        share = np.array([float(row[f"dd{k}"]) for k in ks]) / pdel * 100
        axB.bar(ks + dx, share, width=width * 0.92, color=col, lw=0,
                label=f"{lab}\n{100 * float(row['neutral']):.1f}% of mutations neutral")
    axB.set_xticks(ks)
    axB.set_xticklabels([f"{k}\n{1 - np.exp(-k / 5):.2f}" for k in ks])
    axB.text(-0.02, -0.075, "Δd\ns", transform=axB.transAxes, ha="right", va="top",
             fontsize=6.5, color=style.INK2, linespacing=1.15)
    axB.set_xlabel("Genes lost Δd, fitness loss s = 1 − e$^{-Δd/5}$", labelpad=2)
    axB.set_ylabel("Share of harmful mutations (%)")
    axB.set_ylim(0, 100)
    axB.grid(axis="x", visible=False)
    axB.legend(loc="upper right", bbox_to_anchor=(1.0, 1.0), fontsize=6, handlelength=1.0,
               handletextpad=0.4, borderaxespad=0, labelspacing=0.7)
    axB.text(1, 89, "one gene\nlost", ha="center", va="bottom", fontsize=6, color=style.INK2)
    axB.text(6, 33, "network\nsilenced", ha="center", va="bottom", fontsize=6, color=style.INK2)
    style.panel_label(axB, "B")

    # ---- C: diverging encoding, antagonistic (blue) | additive (gray) | synergistic (orange)
    labels = [lab for _, lab in C_SETS]
    y = np.arange(len(C_SETS))[::-1]
    left = np.zeros(len(C_SETS))
    cats = [("ant", style.BLUE, "antagonistic"), ("add", style.GRAY_LIGHT, "additive"),
            ("syn", style.ORANGE, "synergistic")]
    for col_key, col, lab in cats:
        v = np.array([float(C.loc[k, col_key]) for k, _ in C_SETS]) * 100
        axC.barh(y, v, left=left, height=0.62, color=col, lw=0.8, edgecolor="white", label=lab)
        left += v
    for yi, (k, _) in zip(y, C_SETS):
        ant_add = 100 * (float(C.loc[k, "ant"]) + float(C.loc[k, "add"]))
        axC.text(1.5, yi, f"{ant_add:.0f}%", va="center", ha="left", fontsize=6, color="white",
                 fontweight="bold")
    # 95% bootstrap interval (over genotypes) of the synergistic share, drawn at its left edge
    for yi, (k, _) in zip(y, C_SETS):
        lo, hi = 100 - 100 * float(C.loc[k, "syn_hi"]), 100 - 100 * float(C.loc[k, "syn_lo"])
        axC.plot([lo, hi], [yi, yi], color=style.INK, lw=0.7, solid_capstyle="butt", zorder=3)
    axC.set_yticks(y); axC.set_yticklabels(labels)
    axC.set_xlim(0, 100); axC.set_xlabel("Share of harmful × harmful pairs (%)")
    axC.grid(axis="y", visible=False)
    axC.tick_params(axis="y", length=0)
    axC.legend(loc="lower center", bbox_to_anchor=(0.3, 1.02), ncol=3, fontsize=6, handlelength=1.0,
               handletextpad=0.4, columnspacing=0.9, borderaxespad=0.2)
    axC.text(-0.75, -0.27, "p = 1. White: % antagonistic or additive; black line: 95% CI of the synergistic\n"
             "share. 1000 genotypes per row, all 19,900 site pairs. Synergy at p = 1 is rare (2–3%).",
             transform=axC.transAxes, fontsize=5.8, color=style.INK2, va="top")
    style.panel_label(axC, "C", x=-0.75, y=1.175)

    style.save(fig, "fig2")


if __name__ == "__main__":
    main()
