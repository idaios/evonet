#!/usr/bin/env python3
"""Compare the genotype-level Feynman-Kac (spine) prediction of pedigree
contributions with (i) the class-only prediction (DT)^k 1 and (ii) the observed
contributions of results/transmission (read only).

Per condition:
 A. mean c_k by class: FK (individuals of the final population) vs class-only.
    Observed values are re-computed from the run's lineage.tsv (cohorts >= 1000).
 B. within class 0: slope of FK c_k on the one-step predictor
    p_k = (w/wbar) sum_b h(b) v_{k-1}(b)  (h from the FK first step, v from the run's
    trans.tsv, i.e. exactly the analysis of analyze_transmission.py, but with
    the theoretical c_k instead of the realised one) -> the theoretical A_k.
 C. the quenched-reversion formula for class 1 (Proposition 4.3) evaluated with
    each class-1 genotype's own one-step reversion probability h(0).
Usage: idea2_fk_analyse.py COND ...
"""
import glob
import os
import sys

import numpy as np

SCR = "/tmp/claude-1000/s/172599738201/scratchpad/mathB"
BASE = "/mnt/storage/Projects/evonet/results/transmission"
LAGS = [1, 2, 5, 10, 20, 50, 100]
NC = 11


def trans(path):
    W = np.zeros((NC, NC)); occ = np.zeros(NC); fit = np.zeros(NC)
    for line in open(path).readlines()[1:]:
        v = line.rstrip("\n").split("\t"); a = int(v[1]); fit[a] = float(v[2])
        if v[0] == "occupancy": occ[a] = float(v[3])
        else: W[a] += (1.0 if v[0] == "clonal" else 0.5) * np.array(v[4:], float)
    n = W.sum(1, keepdims=True)
    T = np.divide(W, n, out=np.zeros_like(W), where=n > 0)
    wbar = (occ * fit).sum() / occ.sum()
    return T, fit / wbar, occ / occ.sum()


def observed(path):
    with open(path) as f:
        h = f.readline().rstrip("\n").split("\t")
    col = {c: j for j, c in enumerate(h)}
    d = np.loadtxt(path, skiprows=1, usecols=[col["cohort"], col["distance"]] + [col[f"c{k}"] for k in LAGS])
    d = d[d[:, 0] >= 1000]
    return {a: d[d[:, 1] == a, 2:].mean(0) if np.any(d[:, 1] == a) else None for a in range(NC)}


def main():
    for cond in sys.argv[1:]:
        files = sorted(glob.glob(f"{SCR}/fk/{cond}_rep*.tsv"))
        if not files:
            continue
        agg = {"fk": {}, "lump": {}, "obs": {}, "fknorm": {}}
        slopes, quench, lumpq = [], [], []
        for fpath in files:
            rep = fpath.split("_")[-1][:-4]
            T, rel, occ = trans(f"{BASE}/{cond}/{rep}.trans.tsv")
            DT = rel[:, None] * T
            v = [np.ones(NC)]
            for _ in range(100):
                v.append(DT @ v[-1])
            hdr = open(fpath).readlines()[1].rstrip("\n").split("\t")
            x = np.loadtxt(fpath, skiprows=2)
            cls = x[:, 1].astype(int)
            H = x[:, 3:3 + NC]
            C = x[:, 3 + NC:]
            # population weights: class-0 rows are a subsample; reweight to class occupancy
            mean_all = sum(occ[a] * C[cls == a].mean(0) for a in range(NC) if np.any(cls == a)) / \
                sum(occ[a] for a in range(NC) if np.any(cls == a))
            obs = observed(f"{BASE}/{cond}/{rep}.lineage.tsv")
            for a in (0, 1, 2):
                if np.sum(cls == a) < 3 or obs[a] is None:
                    continue
                agg["fk"].setdefault(a, []).append(C[cls == a].mean(0))
                agg["fknorm"].setdefault(a, []).append(C[cls == a].mean(0) / mean_all)
                agg["lump"].setdefault(a, []).append(np.array([v[k][a] for k in LAGS]))
                agg["obs"].setdefault(a, []).append(obs[a])
            # B: theoretical slope within class 0
            i0 = cls == 0
            sl = []
            for j, k in enumerate(LAGS):
                if k == 1:
                    sl.append(np.nan); continue
                p = rel[0] * (H[i0] @ v[k - 1])
                c = C[i0, j]
                sl.append(np.cov(c, p)[0, 1] / np.var(p, ddof=1))
            slopes.append(sl)
            # C: quenched reversion, class 1
            i1 = cls == 1
            if np.sum(i1) >= 3:
                a1 = rel[1]
                r = H[i1, 0]
                stay = H[i1, 1]
                # lineage weight: a1 per generation in class 1; leaves to class 0 (value v0)
                # or to worse classes (value v_b, class-level); stays with prob stay
                vinf = v[100]
                out = H[i1] @ vinf - stay * vinf[1]
                q = a1 * out / (1 - a1 * stay)
                quench.append(q.mean())
                rbar, sbar, obar = r.mean(), stay.mean(), out.mean()
                lumpq.append(a1 * obar / (1 - a1 * sbar))
        print(f"\n=== {cond}: {len(files)} runs")
        for a in sorted(agg["fk"]):
            f = np.mean(agg["fk"][a], 0); fn = np.mean(agg["fknorm"][a], 0)
            l = np.mean(agg["lump"][a], 0); o = np.mean(agg["obs"][a], 0)
            print(f" class {a}: lag " + "  ".join(f"{k}" for k in LAGS))
            print("   observed     " + " ".join(f"{z:.3f}" for z in o))
            print("   class-only   " + " ".join(f"{z:.3f}" for z in l))
            print("   FK genotype  " + " ".join(f"{z:.3f}" for z in f))
            print("   FK normalised" + " ".join(f"{z:.3f}" for z in fn))
        s = np.array(slopes)
        print(" B. theoretical within-class-0 slope (FK c_k on one-step predictor), mean +- sd over runs")
        print("   " + "  ".join(f"k{k} {np.nanmean(s[:, j]):.2f}+-{np.nanstd(s[:, j]):.2f}" for j, k in enumerate(LAGS)))
        if quench:
            print(f" C. class 1, k=inf: quenched-reversion formula {np.mean(quench):.3f}; "
                  f"same formula with pooled (annealed) rates {np.mean(lumpq):.3f}")


if __name__ == "__main__":
    main()
