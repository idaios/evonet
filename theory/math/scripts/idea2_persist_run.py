#!/usr/bin/env python3
"""Driver for idea2_persist.c: per-generation persistence of the fragility deviation
along the selected lineage (FK operator D M) vs the population regression rho.

For class-0 genotypes of a run's final population (results/transmission, read only):
  R_FK(1)  = slope of (w/wbar) E[eps(G1)] on eps(g)   (all children, as in D M)
  R_c0(1)  = slope of E[eps(G1) | G1 in class 0] on eps(g)   (the draft's rho estimator)
eps uses lag m = 20 class values (V = v_19, Vc = v_20).
Usage: idea2_persist_run.py COND REP [REP ...]
"""
import os
import subprocess
import sys

import numpy as np

SCR = "/tmp/claude-1000/s/172599738201/scratchpad/mathB"
BASE = "/mnt/storage/Projects/evonet/results/transmission"
NC = 11
R1, R2, R2B, NSEL = 200, 200, 4000, 120


def trans(path):
    W = np.zeros((NC, NC)); occ = np.zeros(NC); fit = np.zeros(NC)
    for line in open(path).readlines()[1:]:
        v = line.rstrip("\n").split("\t"); a = int(v[1]); fit[a] = float(v[2])
        if v[0] == "occupancy": occ[a] = float(v[3])
        else: W[a] += (1.0 if v[0] == "clonal" else 0.5) * np.array(v[4:], float)
    n = W.sum(1, keepdims=True)
    T = np.divide(W, n, out=np.zeros_like(W), where=n > 0)
    wbar = (occ * fit).sum() / occ.sum()
    return (fit / wbar)[:, None] * T, fit / wbar, wbar


def main():
    cond = sys.argv[1]
    mu = cond.split("_mu")[1].split("_")[0]
    for rep in sys.argv[2:]:
        out = f"{SCR}/persist_{cond}_{rep}.tsv"
        DT, rel, wbar = trans(f"{BASE}/{cond}/{rep}.trans.tsv")
        v = [np.ones(NC)]
        for _ in range(20):
            v.append(DT @ v[-1])
        if not os.path.exists(out):
            pool = f"{SCR}/pools/{cond}_{rep}.txt"
            d = subprocess.run([f"{SCR}/idea2_fk", pool, "0", "0", "none", "1", "1", "1", "1"],
                               capture_output=True, text=True, check=True).stdout.splitlines()[1:]
            cls = np.array([int(l.split("\t")[1]) for l in d])
            rng = np.random.default_rng(int(rep[3:]))
            sel = np.sort(rng.choice(np.flatnonzero(cls == 0), NSEL, replace=False))
            cmd = ["nice", "-n", "10", f"{SCR}/idea2_persist", pool, mu, f"{wbar:.10f}",
                   ",".join(f"{x:.10g}" for x in v[19]), ",".join(f"{x:.10g}" for x in v[20]),
                   str(R1), str(R2), str(R2B), str(int(rep[3:]) + 99), ",".join(map(str, sel))]
            with open(out, "w") as f:
                subprocess.run(cmd, stdout=f, check=True)
        x = np.loadtxt(out, skiprows=1)
        e, pr, pc = x[:, 2], x[:, 3], x[:, 4]
        # sampling variance of eps(g): rel0^2 Var_b(V)/R2B, Var over the offspring class distribution;
        # approximated by the variance implied by the mean one-step class distribution (DT row 0)
        T0 = DT[0] / rel[0]
        varV = T0 @ v[19] ** 2 - (T0 @ v[19]) ** 2
        noise = rel[0] ** 2 * varV / R2B
        ve = np.var(e) - noise
        rfk = rel[0] * np.cov(pr, e, bias=True)[0, 1] / ve
        ok = np.isfinite(pc)
        rc0 = np.cov(pc[ok], e[ok], bias=True)[0, 1] / (np.var(e[ok]) - noise)
        print(f"{cond} {rep}: sd(eps) {np.sqrt(ve):.4f} (noise sd {np.sqrt(noise):.4f}); "
              f"R_FK(1) = {rfk:.3f};  R_c0(1) [draft rho estimator] = {rc0:.3f}; "
              f"mean frac class-0 children {x[:, 5].mean():.3f}", flush=True)


if __name__ == "__main__":
    main()
