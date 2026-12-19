#!/usr/bin/env python3
"""Test of Proposition 8 (reproductive value of a carrier of one deleterious
allele under recombination): v1 / v0 = a (1 - q) / (1 - a q), q = (1 - r/2)(1 - rho_rev),
a = w_1 / wbar; the same for free and crossover recombination.

Runs a scratch build of evonet (NOT the in-tree binary) at N = 1000, mu = 2, the
transmission settings, for several recombination probabilities r, and reads the
observed mean pedigree contribution c50 of class-0 and class-1 individuals
(cohorts >= 1000). rho_rev is calibrated once from r = 0 (clonal) runs.
Usage: idea2_rsweep.py [reps]
"""
import glob
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

SCR = "/tmp/claude-1000/s/172599738201/scratchpad/mathB"
BIN = SCR + "/repo/evonet"
OUT = SCR + "/rsweep"
MODEL = ["-n", "10", "-bits", "10", "-target", "1100110011", "-s", "5", "-p", "1", "-N", "1000",
         "-mu", "2", "-generations", "3000", "-freq", "100", "-lineage", "50", "-lineage_out", "1",
         "-trans", "1000"]
RS = [("0", "free"), ("0.1", "free"), ("0.25", "free"), ("0.5", "free"), ("1", "free"),
      ("0.1", "crossover"), ("1", "crossover")]


def run(task):
    r, mode, rep = task
    pre = f"{OUT}/r{r}_{mode}_{rep}"
    if not os.path.exists(pre + ".info.txt") or "final_generation" not in open(pre + ".info.txt").read():
        args = MODEL + ["-seed", str(4242 + rep), "-out", pre]
        if r != "0":
            args += ["-recomb", r, "-recomb_mode", mode]
        subprocess.run(["nice", "-n", "10", BIN] + args, check=True, stdout=subprocess.DEVNULL)
    return pre


def summarise(pre):
    h = open(pre + ".lineage.tsv").readline().rstrip("\n").split("\t")
    col = {c: i for i, c in enumerate(h)}
    d = np.loadtxt(pre + ".lineage.tsv", skiprows=1, usecols=[col["cohort"], col["distance"], col["c50"]])
    d = d[d[:, 0] >= 1000]
    occ = np.zeros(11); fit = np.exp(-np.arange(11) / 5)
    for line in open(pre + ".trans.tsv"):
        v = line.split("\t")
        if v[0] == "occupancy":
            occ[int(v[1])] = float(v[3])
    wbar = (occ * fit).sum() / occ.sum()
    return d[d[:, 1] == 0, 2].mean(), d[d[:, 1] == 1, 2].mean(), fit[1] / wbar


def main():
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    os.makedirs(OUT, exist_ok=True)
    tasks = [(r, m, k) for r, m in RS for k in range(reps)]
    with ThreadPoolExecutor(3) as ex:
        pres = list(ex.map(run, tasks))
    res = {}
    for (r, m, k), p in zip(tasks, pres):
        res.setdefault((r, m), []).append(summarise(p))
    v0c, v1c, ac = np.mean(res[("0", "free")], 0)
    ratio0 = v1c / v0c
    rho_rev = ratio0 * (1 - ac) / (ac * (1 - ratio0))      # solves a x/(1 - a(1-x)) = ratio0
    print(f"clonal calibration: v1/v0 = {ratio0:.4f}, a = {ac:.4f} -> rho_rev = {rho_rev:.4f}")
    print("r     mode       v0     v1    v1/v0 obs (+-sd)   pred (segregation only)  pred (+rho_rev)")
    for (r, m), x in res.items():
        x = np.array(x)
        rat = x[:, 1] / x[:, 0]
        a = x[:, 2].mean()
        rr = float(r)
        q1 = 1 - rr / 2
        q2 = q1 * (1 - rho_rev)
        p1 = a * (1 - q1) / (1 - a * q1)
        p2 = a * (1 - q2) / (1 - a * q2)
        print(f"{r:5s} {m:9s} {x[:, 0].mean():.3f} {x[:, 1].mean():.3f}   {rat.mean():.3f} (+-{rat.std():.3f})"
              f"          {p1:.3f}                 {p2:.3f}")


if __name__ == "__main__":
    main()
