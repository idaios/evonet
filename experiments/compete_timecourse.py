#!/usr/bin/env python3
"""Share of the higher-transmission network over time in the conflict pairs of
compete.py: competitions re-run with the same seeds for several lengths K, and
the prediction from each network grown alone. Run after compete.py with the
same --pairs and --reps."""
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compete import K, MU, N, ROOT, column, evonet, table  # noqa: E402

OUT = os.path.join(ROOT, "results", "compete")
PAIRS, REPS, R = 8, 20, 10
TIMES = [2, 5, 10, 20, 50, 100]


def genotypes(path):
    with open(path) as f:
        return [l.strip() for l in f]


cand = genotypes(f"{OUT}/cands.txt")


def run(task):
    q, r, t = task
    pre = f"{OUT}/time{q}_{r}_{t}"
    evonet(["-N", N, "-mu", MU, "-generations", t, "-freq", t, "-lineage", t, "-lineage_out", 1,
            "-init_file", f"{OUT}/fight{q}_{r}.init", "-seed", 20000 + 100 * q + r, "-out", pre])
    s = column(pre + ".lineage.tsv", f"c{t}")[:N // 2].sum() / N
    for e in ("lineage.tsv", "stats.tsv", "info.txt"):
        os.remove(f"{pre}.{e}")
    return s


qs = range(PAIRS, 2 * PAIRS)
tasks = [(q, r, t) for q in qs for t in TIMES for r in range(REPS)]
with ThreadPoolExecutor(4) as ex:
    res = dict(zip(tasks, ex.map(run, tasks)))
print("share of the network with higher one-generation transmission, observed / predicted")
print("pair  " + "  ".join(f"{'t=' + str(t):>11}" for t in TIMES))
tot = {t: [[], []] for t in TIMES}
for q in qs:
    g = genotypes(f"{OUT}/fight{q}_0.init")
    w = [np.mean([column(f"{OUT}/alone{cand.index(x)}_{r}.stats.tsv", "mean_fitness") for r in range(R)], axis=0)
         for x in (g[0], g[-1])]
    row = []
    for t in TIMES:
        o = np.mean([res[(q, r, t)] for r in range(REPS)])
        p = 1 / (1 + np.exp(-np.log(w[0][:t] / w[1][:t]).sum()))
        tot[t][0].append(o); tot[t][1].append(p)
        row.append(f"{o:.3f}/{p:.3f}")
    print(f"{q - PAIRS + 1:>4}  " + "  ".join(f"{x:>11}" for x in row))
print("mean  " + "  ".join(f"{np.mean(tot[t][0]):.3f}/{np.mean(tot[t][1]):.3f}" for t in TIMES))
