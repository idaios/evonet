#!/usr/bin/env python3
"""Head-to-head competition of equally fit networks with different fragility
(idea 2; theory/theory.md, Result 2d). No recombination: the two networks are
unrelated, so crosses between them would mostly fail.

1. Candidates: the commonest optimal genotype of many short adaptation runs.
2. Each candidate's one-generation transmission (mean fitness of its offspring,
   m) and probability that a mutation is harmful (p_worse).
3. Pairs: "robust": the two measures agree (one network better on both);
   "conflict": network M has the higher m but also the higher p_worse (many mild
   harmful mutations), network S fewer but more severe ones.
4. Each network alone: mean fitness of its mutant cloud, generation by
   generation. Prediction without free parameters: the log odds of the two
   groups change by ln(wbar_1(t) / wbar_2(t)) per generation.
5. Competition: N/2 + N/2, ancestry share after K generations (pedigree).

Usage: compete.py [--jobs 4] [--pairs 8] [--reps 20] [--out results/compete]
"""
import argparse
import os
import subprocess
from collections import Counter
from concurrent.futures import ThreadPoolExecutor

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MODEL = ["-n", "10", "-bits", "10", "-target", "1100110011", "-s", "5", "-p", "1"]
N, MU, K = 1000, 0.5, 100


def evonet(args):
    subprocess.run(["nice", "-n", "10", os.path.join(ROOT, "evonet")] + MODEL + [str(a) for a in args], check=True)


def table(path):
    with open(path) as f:
        h = f.readline().rstrip("\n").split("\t")
        return h, [l.rstrip("\n").split("\t") for l in f]


def column(path, name):
    h, rows = table(path)
    return np.array([float(r[h.index(name)]) for r in rows])


def candidate(i, out):
    pre = f"{out}/cand{i}"
    if not os.path.exists(pre + ".pop.tsv"):
        evonet(["-N", 100, "-mu", 0.1, "-generations", 20000, "-target_fitness", 0.95, "-freq", 1000,
                "-dump_freq", 1000000, "-seed", 500 + i, "-out", pre])
    h, rows = table(pre + ".pop.tsv")
    last = rows[-1][0]
    keep = [h.index(f"R{w}_{g}") for w in (1, 2) for g in range(10)]
    c = Counter(" ".join(r[j] for j in keep) for r in rows if r[0] == last and r[h.index("distance")] == "0")
    return c.most_common(1)[0][0] if c else None


def write_init(path, groups):
    with open(path, "w") as f:
        for g, n in groups:
            f.write((g + "\n") * n)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--pairs", type=int, default=8)
    ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--candidates", type=int, default=150)
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "compete"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    ex = ThreadPoolExecutor(a.jobs)

    g = [c for c in ex.map(lambda i: candidate(i, a.out), range(a.candidates)) if c]
    write_init(f"{a.out}/cands.txt", [(x, 1) for x in g])
    evonet(["-N", len(g), "-mu", MU, "-generations", 1, "-freq", 1, "-lineage", 1, "-lineage_out", 20000,
            "-init_file", f"{a.out}/cands.txt", "-seed", 1, "-out", f"{a.out}/score"])
    m = column(f"{a.out}/score.lineage.tsv", "offspring_mean_fitness")
    pw = column(f"{a.out}/score.lineage.tsv", "p_worse")
    print(f"{len(g)} optimal networks: p_worse {pw.min():.3f}-{pw.max():.3f}, offspring mean fitness "
          f"{m.min():.4f}-{m.max():.4f}, correlation {np.corrcoef(pw, m)[0, 1]:.2f}")

    # pairs (i, j), i = higher one-generation transmission; each network used once per type
    def choose(score):
        used, res = set(), []
        for s, i, j in sorted(((score(i, j), i, j) for i in range(len(g)) for j in range(len(g)) if i != j), reverse=True):
            if s > 0 and i not in used and j not in used:
                res.append((i, j)); used |= {i, j}
            if len(res) == a.pairs:
                break
        return res
    sm, sp = m.std(), pw.std()
    pairs = [("robust", p) for p in choose(lambda i, j: min((m[i] - m[j]) / sm, (pw[j] - pw[i]) / sp))]
    pairs += [("conflict", p) for p in choose(lambda i, j: min((m[i] - m[j]) / sm, (pw[i] - pw[j]) / sp))]

    def alone(task):
        x, r = task
        pre = f"{a.out}/alone{x}_{r}"
        write_init(pre + ".init", [(g[x], N)])
        evonet(["-N", N, "-mu", MU, "-generations", K, "-freq", 1, "-init_file", pre + ".init", "-seed", 9000 + r, "-out", pre])
        return column(pre + ".stats.tsv", "mean_fitness")
    nets = sorted({x for _, p in pairs for x in p})
    R = 10
    w = list(ex.map(alone, [(x, r) for x in nets for r in range(R)]))
    wbar = {x: np.mean(w[k * R:(k + 1) * R], axis=0) for k, x in enumerate(nets)}

    def fight(task):
        q, (i, j), r = task
        pre = f"{a.out}/fight{q}_{r}"
        write_init(pre + ".init", [(g[i], N // 2), (g[j], N // 2)])
        evonet(["-N", N, "-mu", MU, "-generations", K, "-freq", K, "-lineage", K, "-lineage_out", 1,
                "-init_file", pre + ".init", "-seed", 20000 + 100 * q + r, "-out", pre])
        ck = column(pre + ".lineage.tsv", f"c{K}")
        return ck[:N // 2].sum() / N
    share = list(ex.map(fight, [(q, p, r) for q, (_, p) in enumerate(pairs) for r in range(a.reps)]))

    print(f"N = {N}, mu = {MU}, {K} generations, {a.reps} competitions per pair. Network 1 has the higher "
          "one-generation transmission.")
    print("type      p_worse 1/2    m 1/2            log-odds/gen: one-gen  long-run   observed share of 1 (+-CI)  long-run pred")
    with open(f"{a.out}/summary.tsv", "w") as f:
        f.write("type\tp_worse1\tp_worse2\tm1\tm2\tsigma_onegen\tsigma_longrun\tshare\tshare_ci\tshare_pred\n")
        for q, (kind, (i, j)) in enumerate(pairs):
            s = np.array(share[q * a.reps:(q + 1) * a.reps])
            one = np.log(m[i] / m[j])
            L = np.log(wbar[i][:K] / wbar[j][:K]).sum()
            p, h = s.mean(), 2.09 * s.std(ddof=1) / np.sqrt(a.reps)
            pr = 1 / (1 + np.exp(-L))
            f.write("\t".join(map(str, (kind, pw[i], pw[j], m[i], m[j], one, L / K, p, h, pr))) + "\n")
            print(f"{kind:9s} {pw[i]:.3f}/{pw[j]:.3f}  {m[i]:.4f}/{m[j]:.4f}   {one:+.4f}   {L / K:+.4f}    {p:.2f}+-{h:.2f}   {pr:.2f}")


if __name__ == "__main__":
    main()
