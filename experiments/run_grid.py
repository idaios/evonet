#!/usr/bin/env python3
"""Grid of evonet runs for the second paper (ideas 1 and 2).

Factors: population size N x mutation rate mu (spanning N*mu < 1 to >> 1),
recombination (none / one crossover / free), environment (constant / shifting).
Each run is written to OUTDIR/<condition>/rep<k>.{stats.tsv,info.txt}.
Finished runs (info.txt with final_generation) are skipped, so the script can
be stopped and restarted.

--design phase: shifting environments only, 3000 generations, stats every 25
generations (10 points per shift interval) and 1000 random double mutants per
probed genotype (-neigh2), to resolve neighbourhoods by time since a shift.
Seeds equal those of the same condition in the main grid, so the evolutionary
trajectories are the same up to generation 3000 (probes use their own RNG).

--design transmission: idea 2. Constant environment, N = 1000, mu in {0.05, 0.5,
2} x recombination. Counts the parent-to-offspring fitness-class matrix from
generation 1000 on and, every 100 generations, tabulates every ancestor's
neighbourhood, 200 simulated offspring and its contributions up to 100
generations later. Each run leaves its final population in rep<k>.pop.tsv.

Usage: experiments/run_grid.py [--design main|phase|transmission] [--jobs 6] [--reps 20]
                               [--out results/grid] [--dry-run]
"""
import argparse
import itertools
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIN = os.path.join(ROOT, "evonet")

N_VALUES = [100, 1000]
MU_VALUES = [0.005, 0.05, 0.5]
RECOMB = {"none": [], "crossover": ["-recomb", "0.5", "-recomb_mode", "crossover"],
          "free": ["-recomb", "0.5", "-recomb_mode", "free"]}
ENV = {"constant": [], "shifting": ["-shift", "250", "2"]}

# shared settings: 10 genes, 10 bits per region, mixed target (needs repression),
# linear fitness exponent, probes every 100 generations
COMMON = ["-n", "10", "-bits", "10", "-target", "1100110011", "-s", "5", "-p", "1",
          "-generations", "5000", "-freq", "100", "-neigh", "20", "-null_walk", "10000",
          "-lineage", "20"]
PHASE = ["-n", "10", "-bits", "10", "-target", "1100110011", "-s", "5", "-p", "1",
         "-generations", "3000", "-freq", "25", "-neigh", "20", "-null_walk", "10000",
         "-neigh2", "1000"]

TRANSMISSION = ["-n", "10", "-bits", "10", "-target", "1100110011", "-s", "5", "-p", "1",
                "-generations", "5000", "-freq", "100", "-lineage", "100",
                "-lineage_out", "200", "-trans", "1000", "-dump_freq", "5000"]
SETTINGS = {"main": COMMON, "phase": PHASE, "transmission": TRANSMISSION}


def conditions(design):
    if design == "transmission":
        for ci, (mu, rc) in enumerate(itertools.product([0.05, 0.5, 2], RECOMB)):
            yield 100 + ci, f"N1000_mu{mu}_{rc}", dict(N=1000, mu=mu, recomb=rc, env="constant"), \
                ["-N", "1000", "-mu", str(mu)] + RECOMB[rc]
        return
    for ci, (N, mu, rc, env) in enumerate(itertools.product(N_VALUES, MU_VALUES, RECOMB, ENV)):
        name = f"N{N}_mu{mu}_{rc}_{env}"
        args = ["-N", str(N), "-mu", str(mu)] + RECOMB[rc] + ENV[env]
        yield ci, name, dict(N=N, mu=mu, recomb=rc, env=env), args


def finished(prefix):
    try:
        with open(prefix + ".info.txt") as f:
            return any(line.startswith("final_generation") for line in f)
    except OSError:
        return False


def run(cmd, prefix):
    r = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    return prefix, r.returncode, r.stderr.strip()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--design", choices=list(SETTINGS), default="main")
    ap.add_argument("--out", default=None)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    if a.out is None:
        a.out = os.path.join(ROOT, "results", "grid" if a.design == "main" else a.design)
    common = SETTINGS[a.design]

    os.makedirs(a.out, exist_ok=True)
    todo = []
    with open(os.path.join(a.out, "conditions.tsv"), "w") as man:
        man.write("condition\tN\tmu\tNmu\trecomb\tenv\n")
        for ci, name, meta, args in conditions(a.design):
            if a.design == "phase" and meta["env"] != "shifting":
                continue
            man.write(f"{name}\t{meta['N']}\t{meta['mu']}\t{meta['N'] * meta['mu']:g}\t"
                      f"{meta['recomb']}\t{meta['env']}\n")
            d = os.path.join(a.out, name)
            os.makedirs(d, exist_ok=True)
            for k in range(1, a.reps + 1):
                prefix = os.path.join(d, f"rep{k}")
                if finished(prefix):
                    continue
                seed = 100000 * (ci + 1) + k      # fixed per condition and replicate
                todo.append(([BIN] + common + args + ["-seed", str(seed), "-out", prefix], prefix))

    print(f"{len(todo)} runs to do", flush=True)
    if a.dry_run:
        for cmd, _ in todo[:3]:
            print(" ".join(cmd))
        return
    done = failed = 0
    with ThreadPoolExecutor(max_workers=a.jobs) as ex:
        for fut in as_completed([ex.submit(run, c, p) for c, p in todo]):
            prefix, rc, err = fut.result()
            done += 1
            if rc != 0:
                failed += 1
                print(f"FAILED {prefix}: {err}", file=sys.stderr, flush=True)
            if done % 20 == 0 or done == len(todo):
                print(f"{done}/{len(todo)} done, {failed} failed", flush=True)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
