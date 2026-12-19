#!/usr/bin/env python3
"""Neighbourhoods of evolved evonet genotypes right after an environmental shift
(Section 6 of idea1_neighbourhoods.md).

Genotypes: optimal (d = 0) individuals at generation 5000 of
results/transmission runs (constant environment, N = 1000).  For each of
NJ random pairs J of target genes, the target is flipped at J and we compare
  pop    : the evolved genotypes, profiled under the new target
  null_a : the same genotypes after a WALK-step neutral walk on the OLD plateau
           (uniform on the old optimum plateau), profiled under the new target
  null_b : evonet's own null: neutral walk of WALK steps under the NEW target
Columns: nu (neutral), b (fitter), del1, del2, q, P(b = 0).
Usage: python shift_experiment.py NWTOOL GENODIR [NJ WALK]
"""
import sys
import subprocess
import numpy as np

tool, gdir = sys.argv[1], sys.argv[2]
NJ = int(sys.argv[3]) if len(sys.argv) > 3 else 5
WALK = int(sys.argv[4]) if len(sys.argv) > 4 else 10000
target = "1100110011"
rng = np.random.default_rng(5)
conds = ["N1000_mu0.05_none", "N1000_mu0.5_none", "N1000_mu2_none", "N1000_mu0.5_crossover",
         "N1000_mu0.5_free", "N1000_mu0.05_free"]


def call(args, inp):
    return subprocess.run(["nice", "-n", "10", tool] + args, input=inp, capture_output=True,
                          text=True).stdout


def prof(inp, tgt):
    out = call(["profile", "-target", tgt], inp).strip().split("\n")[1:]
    return np.array([[float(v) for v in ln.split("\t")] for ln in out])


def summary(a):
    return [a[:, 1].mean(), a[:, 2].mean(), a[:, 3].mean(), a[:, 4].mean(), a[:, 5].mean(),
            (a[:, 2] == 0).mean()]


Js = [rng.choice(10, 2, replace=False) for _ in range(NJ)]
print("condition\tset\tnu\tb\tdel1\tdel2\tq\tP(b=0)")
for c in conds:
    geno = open(f"{gdir}/geno_{c}.txt").read()
    pre = prof(geno, target)
    walked_old = call(["rwalk", str(WALK), "17", "-target", target], geno)
    pre_null = prof(walked_old, target)
    print(f"{c}\tbefore:pop\t" + "\t".join(f"{v:.5f}" for v in summary(pre)))
    print(f"{c}\tbefore:null\t" + "\t".join(f"{v:.5f}" for v in summary(pre_null)))
    acc = {"pop": [], "null_a": [], "null_b": []}
    for J in Js:
        t = list(target)
        for j in J:
            t[j] = "1" if t[j] == "0" else "0"
        tn = "".join(t)
        acc["pop"].append(prof(geno, tn))
        acc["null_a"].append(prof(walked_old, tn))
        walked_new = call(["rwalk", str(WALK), "19", "-target", tn], geno)
        acc["null_b"].append(prof(walked_new, tn))
    for k, v in acc.items():
        a = np.vstack(v)
        print(f"{c}\tafter:{k}\t" + "\t".join(f"{x:.5f}" for x in summary(a)) +
              f"\t(mean d = {a[:, 0].mean():.2f})", flush=True)
