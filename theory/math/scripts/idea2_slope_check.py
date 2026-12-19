#!/usr/bin/env python3
"""Is the within-class slope at k = 2 exactly 1 (Corollary 2.1)? Is the draft's
estimator attenuated? Re-runs the transmission design with a scratch evonet build
and M = 2000 simulated offspring per ancestor (10x the original), then computes the
slope of c_k on the one-step predictor p_k = (w/wbar) sum_b h(b) v_{k-1}(b),
within cohort, modal class, with and without the multinomial noise correction, and
the noise-free IV slope using the exact single-mutant mean fitness q as instrument.
Usage: idea2_slope_check.py
"""
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor

import numpy as np

SCR = "/tmp/claude-1000/s/172599738201/scratchpad/mathB"
BIN = SCR + "/repo/evonet"
OUT = SCR + "/slopecheck"
M = 2000
NC = 11
LAGS = [2, 5, 10, 20]
COMMON = ["-n", "10", "-bits", "10", "-target", "1100110011", "-s", "5", "-p", "1", "-N", "1000",
          "-mu", "2", "-generations", "3500", "-freq", "250", "-lineage", "20", "-lineage_out", str(M),
          "-trans", "1000"]
CONDS = {"none": [], "free": ["-recomb", "0.5", "-recomb_mode", "free"]}


def run(t):
    c, rep = t
    pre = f"{OUT}/{c}_{rep}"
    if not os.path.exists(pre + ".info.txt") or "final_generation" not in open(pre + ".info.txt").read():
        subprocess.run(["nice", "-n", "10", BIN] + COMMON + CONDS[c] + ["-seed", str(777 + rep), "-out", pre],
                       check=True, stdout=subprocess.DEVNULL)
    return pre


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


def slopes(pre):
    DT, rel = trans(pre + ".trans.tsv")
    v = [np.ones(NC)]
    for _ in range(20):
        v.append(DT @ v[-1])
    h = open(pre + ".lineage.tsv").readline().rstrip("\n").split("\t")
    col = {c: i for i, c in enumerate(h)}
    d = np.loadtxt(pre + ".lineage.tsv", skiprows=1)
    d = d[(d[:, col["cohort"]] >= 1000) & (d[:, col["distance"]] == 0)]
    _, ci = np.unique(d[:, col["cohort"]], return_inverse=True)
    cnt = np.bincount(ci)
    within = lambda x: x - (np.bincount(ci, x) / cnt)[ci]
    H = d[:, [col[f"off_d{b}"] for b in range(NC)]]
    q = within(d[:, col["neigh_mean_fitness"]])
    res = {}
    for k in LAGS:
        p = rel[0] * (H @ v[k - 1])
        noise = np.mean(rel[0] ** 2 * (H @ v[k - 1] ** 2) - p ** 2) / (M - 1)
        c = within(d[:, col[f"c{k}"]]); pw = within(p)
        raw = np.mean(c * pw) / np.mean(pw ** 2)
        cor = np.mean(c * pw) / (np.mean(pw ** 2) - noise)
        iv = np.mean(c * q) / np.mean(pw * q)
        res[k] = (raw, cor, iv)
    return res


def main():
    os.makedirs(OUT, exist_ok=True)
    tasks = [(c, r) for c in CONDS for r in range(3)]
    with ThreadPoolExecutor(3) as ex:
        pres = list(ex.map(run, tasks))
    for c in CONDS:
        rs = [slopes(p) for (cc, _), p in zip(tasks, pres) if cc == c]
        print(f"mu=2 {c}, M={M}, {len(rs)} runs: slope of c_k on p_k (raw / noise-corrected / IV on q), mean (sd)")
        for k in LAGS:
            a = np.array([r[k] for r in rs])
            print(f"   k={k:3d}: " + "  ".join(f"{a[:, j].mean():.2f} ({a[:, j].std():.2f})" for j in range(3)))


if __name__ == "__main__":
    main()
