#!/usr/bin/env python3
"""Run the Feynman-Kac spine estimator (idea2_fk.c) on the final populations of
results/transmission (read only) and write one TSV per run to the scratch dir.

For each run: w-bar = time-averaged mean fitness from the run's trans.tsv
(occupancy-weighted, the same w-bar the class-only prediction uses); all
individuals of class >= 1 (PATHS1 paths each) and up to N0 random class-0
individuals (PATHS0 paths each). Mate pool = the run's final population.

Usage: idea2_fk_run.py COND [COND ...]   (e.g. N1000_mu2_none)
Env: FK_BIN (binary), FK_OUT (output dir), FK_JOBS (default 3)
"""
import glob
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

BASE = "/mnt/storage/Projects/evonet/results/transmission"
SCR = "/tmp/claude-1000/s/172599738201/scratchpad/mathB"
BIN = os.environ.get("FK_BIN", SCR + "/idea2_fk")
OUT = os.environ.get("FK_OUT", SCR + "/fk")
JOBS = int(os.environ.get("FK_JOBS", "3"))
N0, PATHS0, PATHS1, K = 150, 2000, 4000, 100


def wbar_of(trans):
    occ, fit = np.zeros(11), np.zeros(11)
    with open(trans) as f:
        next(f)
        for line in f:
            v = line.split("\t")
            if v[0] == "occupancy":
                a = int(v[1]); occ[a] = float(v[3]); fit[a] = float(v[2])
    return (occ * fit).sum() / occ.sum()


def classes(pool):
    """distance of every pool genotype, via a 1-path, K=1 call (cheap)."""
    out = subprocess.run([BIN, pool, "0", "0", "none", "1", "1", "1", "1"], capture_output=True,
                         text=True, check=True).stdout.splitlines()[1:]
    return np.array([int(l.split("\t")[1]) for l in out])


def job(cond, rep):
    mu = cond.split("_mu")[1].split("_")[0]
    mode = cond.split("_")[-1]
    pool = f"{SCR}/pools/{cond}_{rep}.txt"
    wb = wbar_of(f"{BASE}/{cond}/{rep}.trans.tsv")
    d = classes(pool)
    rng = np.random.default_rng(abs(hash((cond, rep))) % 2**32)
    i0 = np.flatnonzero(d == 0)
    i0 = np.sort(rng.choice(i0, min(N0, len(i0)), replace=False))
    i1 = np.flatnonzero(d > 0)
    res = []
    for idx, paths, tag in ((i0, PATHS0, "a"), (i1, PATHS1, "b")):
        if len(idx) == 0:
            continue
        cmd = ["nice", "-n", "10", BIN, pool, mu, "0.5", mode, f"{wb:.10f}", str(K), str(paths),
               str(1 + int(rep[3:]) * 7 + (tag == "b")), ",".join(map(str, idx))]
        res.append(subprocess.run(cmd, capture_output=True, text=True, check=True).stdout)
    with open(f"{OUT}/{cond}_{rep}.tsv", "w") as f:
        f.write(f"# wbar {wb:.10f}\n")
        f.write(res[0])
        for r in res[1:]:
            f.write("".join(r.splitlines(True)[1:]))
    return cond, rep


def main():
    os.makedirs(OUT, exist_ok=True)
    tasks = []
    for cond in sys.argv[1:]:
        for p in sorted(glob.glob(f"{BASE}/{cond}/rep*.trans.tsv")):
            rep = os.path.basename(p).split(".")[0]
            if not os.path.exists(f"{OUT}/{cond}_{rep}.tsv"):
                tasks.append((cond, rep))
    with ThreadPoolExecutor(JOBS) as ex:
        for c, r in ex.map(lambda t: job(*t), tasks):
            print("done", c, r, flush=True)


if __name__ == "__main__":
    main()
