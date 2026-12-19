"""Falsification test of the mutation-load predictions (Theorem 6 / Prediction P-L1, P-L2).
Runs evonet (scratch build) for p_ctrl x mu x recombination x bits, then compares
  observed  -ln(mean fitness)/mu   and   -ln(frac_optimal)/mu   (generations 3000-6000)
with
  a priori: p_ctrl/2 (control floor) and
  self-consistent Haldane-Muller / Kimura-Maruyama from the exact DFE of the d=0 individuals
  in the final population:  U_del = mu * P_del ;  frac_opt = exp(-sum_k mu P(dd=k) / s_k).
Usage: python netdyn_loadtest.py SIMULATOR
"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from netdyn_lib import Model, read_pop, SCRATCH

BIN = sys.argv[1]
OUT = os.path.join(SCRATCH, "loadtest")
os.makedirs(OUT, exist_ok=True)
GENS = 6000

conds = []
for pc in [0.002, 0.01, 0.05, 0.2]:
    for mu in [0.5, 2.0]:
        for rec in ["none", "free"]:
            conds.append((pc, mu, rec, 10))
for bits in [5, 20]:
    for rec in ["none", "free"]:
        conds.append((0.01, 2.0, rec, bits))
SEEDS = [1, 2, 3]


def run(c, seed):
    pc, mu, rec, bits = c
    pre = os.path.join(OUT, f"pc{pc}_mu{mu}_{rec}_b{bits}_s{seed}")
    if os.path.exists(pre + ".pop.tsv"):
        return pre
    args = ["nice", "-n", "10", BIN, "-n", "10", "-bits", str(bits), "-target", "1100110011", "-s", "5", "-p", "1",
            "-N", "1000", "-mu", str(mu), "-p_ctrl", str(pc), "-generations", str(GENS), "-freq", "50",
            "-dump_freq", str(GENS), "-seed", str(seed), "-out", pre]
    if rec == "free":
        args += ["-recomb", "0.5", "-recomb_mode", "free"]
    subprocess.check_call(args, stdout=subprocess.DEVNULL)
    return pre


jobs = [(c, s) for c in conds for s in SEEDS]
with ThreadPoolExecutor(3) as ex:
    pres = list(ex.map(lambda a: run(*a), jobs))

rng = np.random.default_rng(9)
print("p_ctrl mu rec bits | obs -ln(wbar)/mu  pred(HM, measured P_del)/mu  floor p_ctrl/2 | "
      "obs frac_opt  pred(KM) | P_del  P_del(binding part)  activator frac on-target  off-target open")
for c in conds:
    pc, mu, rec, bits = c
    m = Model(10, bits, p_ctrl=pc)
    w = m.site_weights()
    lw, fo, pdel, pbind, km, act, offo = [], [], [], [], [], [], []
    for s in SEEDS:
        pre = os.path.join(OUT, f"pc{pc}_mu{mu}_{rec}_b{bits}_s{s}")
        st = np.genfromtxt(pre + ".stats.tsv", names=True, delimiter="\t", dtype=None, encoding=None)
        late = st["generation"] >= 3000
        lw.append(-np.log(st["mean_fitness"][late].mean()) / mu)
        fo.append(st["frac_optimal"][late].mean())
        P = read_pop(pre + ".pop.tsv", gen=GENS)
        idx = np.nonzero(P["dist"] == 0)[0]
        idx = rng.choice(idx, min(40, len(idx)), replace=False)
        pd_, pb_, kmv = [], [], []
        isb = np.array([(k % bits) != 0 for k in range(m.L)])
        for i in idx:
            _, d = m.single_mutants(P["r1"][i], P["r2"][i])
            pd_.append(w[d > 0].sum()); pb_.append(w[(d > 0) & isb].sum())
            kmv.append(sum(mu * w[d == k].sum() / (1 - np.exp(-k / 5)) for k in range(1, 11)))
        pdel.append(np.mean(pd_)); pbind.append(np.mean(pb_)); km.append(np.exp(-np.mean(kmv)))
        tgt = np.array([1, 1, 0, 0, 1, 1, 0, 0, 1, 1], bool)
        act.append((P["r2"][:, tgt] & 1).mean()); offo.append((P["r1"][:, ~tgt] & 1).mean())
    print(f"{pc} {mu} {rec} {bits} | {np.mean(lw):.4f} {np.mean(pdel):.4f} {pc / 2:.4f} | "
          f"{np.mean(fo):.4f} {np.mean(km):.4f} | {np.mean(pdel):.4f} {np.mean(pbind):.4f} "
          f"{np.mean(act):.3f} {np.mean(offo):.3f}")
