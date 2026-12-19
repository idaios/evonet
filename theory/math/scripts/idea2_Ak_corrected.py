#!/usr/bin/env python3
"""Corrected first-order fragility formula (Theorem 7 / Corollary 7.2 of
idea2_transmission.md) against the observed slopes of analyze_transmission.py.

Exact identity (variation of constants): with v_m = (DT)^m 1 (class level) and
the lag-m one-step deviation
    eps_m(g) = (w_g / wbar) sum_b h_g(b) v_{m-1}(b) - v_m(class g),
the deviation of the true expected contribution from the class prediction is
    Delta_k(g) = sum_{j=0}^{k-2} [(D M)^j eps_{k-j}](g).
If the deviations are propagated with persistence rho per generation,
the slope of c_k on the one-step predictor p_k is
    A_k^corr = sum_{j=0}^{k-2} rho^j * beta(k, k-j),
    beta(k, m) = regression coefficient of eps_m on eps_k across equally fit individuals.
The draft uses beta = 1 (A_k = (1 - rho^(k-1)) / (1 - rho)).
beta is estimated from results/transmission lineage.tsv (class-0 ancestors, cohort-centred,
multinomial sampling noise of the M = 200 simulated offspring subtracted).
rho: the draft's measured values (theory.md, Result 2d table).
"""
import glob
import sys

import numpy as np

BASE = "/mnt/storage/Projects/evonet/results/transmission"
NC, M = 11, 200
RHO = {"N1000_mu0.5_none": 0.958, "N1000_mu0.5_crossover": 0.663, "N1000_mu0.5_free": 0.677,
       "N1000_mu2_none": 0.887, "N1000_mu2_crossover": 0.632, "N1000_mu2_free": 0.635}
OBS = {"N1000_mu0.5_none": [2.14, 6.38, 8.58, 14.33, 17.81],
       "N1000_mu2_none": [2.30, 4.02, 5.56, 8.14, 8.97],
       "N1000_mu0.5_crossover": [2.11, 2.14, 2.39, 2.40, 2.40],
       "N1000_mu0.5_free": [1.30, 2.77, 2.65, 2.64, 2.63],
       "N1000_mu2_crossover": [2.20, 2.68, 2.78, 2.77, 2.77],
       "N1000_mu2_free": [1.32, 1.89, 1.92, 1.96, 1.96]}
LAGS = [5, 10, 20, 50, 100]


def trans(path):
    W = np.zeros((NC, NC)); occ = np.zeros(NC); fit = np.zeros(NC)
    for line in open(path).readlines()[1:]:
        v = line.rstrip("\n").split("\t"); a = int(v[1]); fit[a] = float(v[2])
        if v[0] == "occupancy": occ[a] = float(v[3])
        else: W[a] += (1.0 if v[0] == "clonal" else 0.5) * np.array(v[4:], float)
    n = W.sum(1, keepdims=True)
    T = np.divide(W, n, out=np.zeros_like(W), where=n > 0)
    wbar = (occ * fit).sum() / occ.sum()
    return (fit / wbar)[:, None] * T, fit / wbar


def run(prefix):
    DT, rel = trans(prefix + ".trans.tsv")
    v = [np.ones(NC)]
    for _ in range(100):
        v.append(DT @ v[-1])
    with open(prefix + ".lineage.tsv") as f:
        h = f.readline().rstrip("\n").split("\t")
    col = {c: j for j, c in enumerate(h)}
    use = [col["cohort"], col["distance"]] + [col[f"off_d{b}"] for b in range(NC)]
    d = np.loadtxt(prefix + ".lineage.tsv", skiprows=1, usecols=use)
    d = d[(d[:, 0] >= 1000) & (d[:, 1] == 0)]
    _, ci = np.unique(d[:, 0], return_inverse=True)
    cnt = np.bincount(ci)
    H = d[:, 2:]

    def within(x):
        return x - (np.bincount(ci, x) / cnt)[ci]

    E = {m: within(rel[0] * H @ v[m - 1]) for m in range(2, 101)}

    def beta(k, m):
        cov = np.mean(E[m] * E[k])
        noise = np.mean(rel[0] ** 2 * (H @ (v[m - 1] * v[k - 1]) - (H @ v[m - 1]) * (H @ v[k - 1]))) / (M - 1)
        var = np.mean(E[k] ** 2)
        nk = np.mean(rel[0] ** 2 * (H @ v[k - 1] ** 2 - (H @ v[k - 1]) ** 2)) / (M - 1)
        return (cov - noise) / (var - nk)
    return {k: [beta(k, m) for m in range(k, 1, -1)] for k in LAGS}


def main():
    conds = sys.argv[1:] or list(RHO)
    for cond in conds:
        res = [run(p[:-10]) for p in sorted(glob.glob(f"{BASE}/{cond}/rep*.trans.tsv"))]
        rho = RHO[cond]
        line_d, line_c = [], []
        for k in LAGS:
            b = np.mean([r[k] for r in res], 0)          # beta(k, k-j), j = 0..k-2
            j = np.arange(k - 1)
            line_d.append((1 - rho ** (k - 1)) / (1 - rho))
            line_c.append(np.sum(rho ** j * b))
        print(f"{cond} (rho={rho}):")
        print("   lag            " + "  ".join(f"{k:6d}" for k in LAGS))
        print("   observed       " + "  ".join(f"{x:6.2f}" for x in OBS[cond]))
        print("   draft A_k      " + "  ".join(f"{x:6.2f}" for x in line_d))
        print("   corrected A_k  " + "  ".join(f"{x:6.2f}" for x in line_c))
        b5 = np.mean([r[5] for r in res], 0)
        print("   beta(5, m) for m = 5,4,3,2: " + " ".join(f"{x:.2f}" for x in b5))


if __name__ == "__main__":
    main()
