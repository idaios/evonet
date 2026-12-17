#!/usr/bin/env python3
"""Idea 2: does the transmission of fitness predict long-term success?
(theory/theory.md, Results 2c and 2d; data from run_grid.py --design transmission)

A. Fitness class only (Result 2c). T is the parent-to-offspring fitness-class
   matrix counted in each run, D = diag(w / mean w). Predicted contributions
   after k generations: c_k = (D T)^k 1. Compared with the observed mean
   contribution of each class. Nothing is fitted.

B. Fragility (Result 2d). Among ancestors of the SAME cohort and the SAME
   fitness (modal class), does an individual's own offspring distribution h_g
   predict its contribution? If class were all that counts after the first
   generation, c_k(g) = (w/mean w) sum_b h_g(b) v_{k-1}(b), v_k = (D T)^k 1,
   so the regression slope of observed on this one-step prediction would be 1
   at every lag k >= 2 (at k = 1 the offspring have not reproduced yet and only
   the parent's own fitness counts). If fragility is inherited the slope grows
   with k, as A_k = (1 - rho^(k-1)) / (1 - rho). h_g comes from M simulated offspring; its
   sampling variance is subtracted from the predictor's variance.

C. rho, measured independently (--persist DIR, see run_persist): regression of
   offspring one-step loss on parent one-step loss, consecutive generations.

The run is the unit of replication; intervals are 95% t-intervals.
Usage: analyze_transmission.py [results/transmission] [--persist]
"""
import argparse
import glob
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.stats import t as tdist

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BURNIN = 1000
NC = 11            # classes: 0..10 mismatches
M = 200            # -lineage_out in the main runs
RECOMB = {"none": [], "crossover": ["-recomb", "0.5", "-recomb_mode", "crossover"],
          "free": ["-recomb", "0.5", "-recomb_mode", "free"]}


def ci(x):
    x = np.asarray([v for v in x if np.isfinite(v)], float)
    if len(x) < 2:
        return (x.mean() if len(x) else np.nan), np.nan
    return x.mean(), tdist.ppf(0.975, len(x) - 1) * x.std(ddof=1) / np.sqrt(len(x))


def load(path):
    with open(path) as f:
        cols = f.readline().rstrip("\n").split("\t")
    return {c: j for j, c in enumerate(cols)}, np.loadtxt(path, skiprows=1, ndmin=2)


def transmission(path):
    """D T and class weights from a trans.tsv file."""
    W = np.zeros((NC, NC))
    occ = np.zeros(NC)
    fit = np.zeros(NC)
    with open(path) as f:
        next(f)
        for line in f:
            v = line.rstrip("\n").split("\t")
            a = int(v[1])
            fit[a] = float(v[2])
            if v[0] == "occupancy":
                occ[a] = float(v[3])
            else:
                W[a] += (1.0 if v[0] == "clonal" else 0.5) * np.array(v[4:], float)
    n = W.sum(1, keepdims=True)
    T = np.divide(W, n, out=np.zeros_like(W), where=n > 0)
    wbar = (occ * fit).sum() / occ.sum()
    return (fit / wbar)[:, None] * T, fit / wbar, occ / occ.sum()


def powers(DT, kmax):
    v = [np.ones(NC)]
    for _ in range(kmax):
        v.append(DT @ v[-1])
    return v


def slope_corrected(y, x, noise):
    """Slope of y on x when x carries sampling noise of known mean variance."""
    vx = x.var() - noise
    return np.mean((x - x.mean()) * (y - y.mean())) / vx if vx > 0 and vx > 0.05 * x.var() else np.nan


def analyse_run(prefix):
    DT, rel, occ = transmission(prefix + ".trans.tsv")
    col, d = load(prefix + ".lineage.tsv")
    d = d[d[:, col["cohort"]] >= BURNIN]
    lags = sorted(int(c[1:]) for c in col if c[0] == "c" and c[1:].isdigit())
    v = powers(DT, max(lags))
    cls = d[:, col["distance"]].astype(int)
    H = d[:, [col[f"off_d{b}"] for b in range(NC)]]
    mode = np.bincount(cls).argmax()
    out = {"lags": lags, "mode": mode, "wbar": 1 / rel[0], "mode_freq": np.mean(cls == mode),
           "obs": {}, "pred": {}, "n": np.bincount(cls, minlength=NC), "slope": {}, "q": {}, "spread": {}}
    inmode = np.flatnonzero(cls == mode)
    coh = d[inmode, col["cohort"]]
    _, ci_ = np.unique(coh, return_inverse=True)
    cnt = np.bincount(ci_)

    def within(x):                       # remove the cohort mean
        return x - (np.bincount(ci_, x) / cnt)[ci_]

    q = within(d[inmode, col["neigh_mean_fitness"]])
    for k in lags:
        c = d[:, col[f"c{k}"]]
        out["obs"][k] = np.array([c[cls == a].mean() if np.any(cls == a) else np.nan for a in range(NC)])
        out["pred"][k] = v[k]
        p = rel[mode] * (H[inmode] @ v[k - 1])
        p2 = rel[mode] ** 2 * (H[inmode] @ v[k - 1] ** 2)
        noise = np.mean(p2 - p ** 2) / (M - 1)
        cw = within(c[inmode])
        pw = within(p)
        out["slope"][k] = slope_corrected(cw, pw, noise) if k > 1 else np.nan
        out["q"][k] = np.mean(cw * q) / np.mean(pw * q) if k > 1 and np.mean(pw * q) > 0 else np.nan
        # top vs bottom fifth of exact mutational neighbourhood, within cohort
        r = np.argsort(np.lexsort((q, ci_)))     # rank within sorted (cohort, q)
        start = np.concatenate(([0], np.cumsum(cnt)[:-1]))[ci_]
        frac = (r - start + 0.5) / cnt[ci_]
        out["spread"][k] = c[inmode][frac > 0.8].mean() - c[inmode][frac < 0.2].mean()
    return out


def persistence(prefix, cmd, pfx):
    """rho: per-parent transmission of one-step loss, consecutive generations."""
    if not os.path.exists(pfx + ".lineage.tsv"):
        with open(prefix + ".pop.tsv") as f, open(pfx + ".init", "w") as g:
            h = f.readline().rstrip("\n").split("\t")
            keep = [h.index(f"R{w}_{i}") for w in (1, 2) for i in range(10)]
            for line in f:
                x = line.split("\t")
                if x[0] == "5000":
                    g.write(" ".join(x[j] for j in keep) + "\n")
        subprocess.run(cmd + ["-init_file", pfx + ".init", "-out", pfx], check=True)
    DT, rel, _ = transmission(prefix + ".trans.tsv")
    col, d = load(pfx + ".lineage.tsv")
    H = d[:, [col[f"off_d{b}"] for b in range(NC)]]
    cls = d[:, col["distance"]].astype(int)
    mode = np.bincount(cls).argmax()
    v = powers(DT, 20)[20]                       # long-term value of an offspring class
    m = H @ v
    noise = (H @ v ** 2 - m ** 2) / (400 - 1)
    gens = np.unique(d[:, col["cohort"]])
    N = int(np.sum(d[:, col["cohort"]] == gens[0]))
    m = m.reshape(len(gens), N)
    noise = noise.reshape(len(gens), N)
    cls = cls.reshape(len(gens), N)
    p1 = d[:, col["parent1"]].astype(int).reshape(len(gens), N)
    p2 = d[:, col["parent2"]].astype(int).reshape(len(gens), N)
    sxy = sxx = sraw = 0.0
    for g in range(1, len(gens)):
        base = m[g - 1][cls[g - 1] == mode].mean()
        x_all, ok_all = m[g - 1] - base, cls[g - 1] == mode
        y = m[g] - m[g][cls[g] == mode].mean()
        yo = cls[g] == mode
        for par, wt in ((p1[g], np.where(p2[g] >= 0, 0.5, 1.0)), (np.where(p2[g] >= 0, p2[g], -1), np.full(N, 0.5))):
            s = (par >= 0) & yo
            s[s] = ok_all[par[s]]
            x = x_all[par[s]]
            sxy += np.sum(wt[s] * x * y[s])
            sraw += np.sum(wt[s] * x ** 2)
            sxx += np.sum(wt[s] * (x ** 2 - noise[g - 1][par[s]]))
    # with few non-neutral offspring the predictor is nearly all sampling noise
    return sxy / sxx if sxx > 0.2 * sraw else np.nan


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dir", nargs="?", default=os.path.join(ROOT, "results", "transmission"))
    ap.add_argument("--persist", action="store_true", help="also measure rho (runs short simulations)")
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    with open(os.path.join(a.dir, "conditions.tsv")) as f:
        conds = [dict(zip(("condition", "N", "mu", "Nmu", "recomb", "env"), l.split())) for l in list(f)[1:]]
    for c in conds:
        pre = sorted(p[:-10] for p in glob.glob(os.path.join(a.dir, c["condition"], "rep*.trans.tsv")))
        pre = [p for p in pre if os.path.exists(p + ".info.txt") and "final_generation" in open(p + ".info.txt").read()]
        if not pre:
            continue
        runs = [analyse_run(p) for p in pre]
        lags = runs[0]["lags"]
        print(f"\n=== {c['condition']}: {len(runs)} runs; mean fitness {np.mean([r['wbar'] for r in runs]):.4f}; "
              f"modal class {sorted(set(int(r['mode']) for r in runs))}, share {np.mean([r['mode_freq'] for r in runs]):.3f}")
        print("A. mean contribution by class, observed +- CI / predicted by (DT)^k 1")
        ntot = sum(r["n"] for r in runs)
        for cl in range(NC):
            if ntot[cl] < 200:
                continue
            row = []
            for k in lags:
                o, h = ci([r["obs"][k][cl] for r in runs])
                p = np.nanmean([r["pred"][k][cl] for r in runs if r["n"][cl] > 0])
                row.append(f"{o:.3f}+-{h:.3f}/{p:.3f}")
            print(f"   class {cl} (n={ntot[cl]}): " + "  ".join(f"k{k} {x}" for k, x in zip(lags, row)))
        print("B. same cohort, same fitness: slope of contribution on one-step prediction")
        for name, key in (("noise-corrected", "slope"), ("instrument q   ", "q"), ("top-bottom 20% ", "spread")):
            print(f"   {name} " + "  ".join("k%d %.2f+-%.2f" % (k, *ci([r[key][k] for r in runs])) for k in lags))
        if a.persist:
            d = os.path.join(a.dir, "persist")
            os.makedirs(d, exist_ok=True)
            jobs = []
            for p in pre:
                rep = os.path.basename(p)
                cmd = ["nice", "-n", "10", os.path.join(ROOT, "evonet"), "-n", "10", "-bits", "10", "-target", "1100110011",
                       "-s", "5", "-p", "1", "-N", c["N"], "-mu", c["mu"], "-generations", "40", "-freq", "1",
                       "-lineage", "1", "-lineage_out", "400", "-seed", str(7000 + int(rep[3:]))] + RECOMB[c["recomb"]]
                jobs.append((p, cmd, os.path.join(d, f"{c['condition']}_{rep}")))
            with ThreadPoolExecutor(a.jobs) as ex:
                rho = list(ex.map(lambda j: persistence(*j), jobs))
            m, h = ci(rho)
            good = [r for r in rho if np.isfinite(r)]
            if len(good) < len(rho):
                print(f"C. rho: too few non-neutral offspring to measure it in {len(rho) - len(good)}/{len(rho)} runs")
                continue
            print(f"C. rho (persistence of fragility, per parental line) = {m:.3f}+-{h:.3f}; A_k = " +
                  "  ".join(f"k{k} {np.mean([(1 - r ** (k - 1)) / (1 - r) if abs(1 - r) > 1e-9 else k - 1 for r in rho]):.2f}" for k in lags))


if __name__ == "__main__":
    main()
