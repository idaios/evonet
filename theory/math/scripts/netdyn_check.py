"""Cross-checks of the re-implementation (netdyn_core.c / netdyn_lib.py) against
(a) the pure-numpy reference, (b) evonet's own development (pop dumps written by
the simulator), (c) evonet's -neigh output, (d) the simulator's mutation and
recombination operators (pop dumps of short runs with a scratch build).

Usage: python netdyn_check.py SIMULATOR_BINARY
"""
import glob
import os
import subprocess
import sys
import numpy as np
from netdyn_lib import Model, read_pop, SCRATCH

BIN = sys.argv[1]
rng = np.random.default_rng(1)
out = os.path.join(SCRATCH, "check")
os.makedirs(out, exist_ok=True)

# (a) C core vs numpy reference
for n, bits, tgt in [(3, 3, "110"), (4, 5, "1010"), (10, 10, "1100110011"), (12, 6, "111000111000"),
                     (16, 31, "1" * 16)]:
    m = Model(n, bits, tgt)
    r1, r2 = m.random_genotypes(1000, rng)
    res = m.eval(r1, r2, extra=True)
    bad = 0
    for g in range(1000):
        per, d, ph, t0 = m.ref_eval(r1[g], r2[g])
        bad += (per != res["period"][g]) or (d != res["dist"][g]) or (ph != res["pheno"][g]) \
            or (t0 != res["trans"][g])
    print(f"(a) n={n} bits={bits}: C core vs numpy reference, mismatches {bad}/1000")

# (b) against simulator-written phenotypes in the transmission results (gen 0 random, gen 5000 evolved)
m = Model()
tot = bad = 0
files = sorted(glob.glob("/mnt/storage/Projects/evonet/results/transmission/*/rep*.pop.tsv"))
for f in files[::3]:
    P = read_pop(f)
    res = m.eval(P["r1"], P["r2"], extra=True)
    fit = m.fit(res["dist"])
    bad += np.sum((res["period"] != P["period"]) | (res["dist"] != P["dist"]) |
                  (res["pheno"] != P["pheno"]) | (np.abs(fit - P["fitness"]) > 1e-5))
    tot += len(P["period"])
print(f"(b) simulator pop dumps ({len(files[::3])} files): mismatches {bad}/{tot}")

# (c) neighbourhood probabilities against -neigh, clonal populations, several p_ctrl, bits
nb = 0
worst = 0.0
for seed in range(1, 41):
    p_ctrl = [0.01, 0.2, 0.5][seed % 3]
    bits = [10, 4, 7][seed % 3]
    pre = os.path.join(out, f"neigh{seed}")
    subprocess.check_call([BIN, "-n", "10", "-bits", str(bits), "-target", "1100110011", "-s", "5",
                           "-p", "1", "-N", "5", "-init", "clonal", "-generations", "0",
                           "-neigh", "1", "-p_ctrl", str(p_ctrl), "-dump_freq", "1", "-seed", str(seed),
                           "-out", pre], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    P = read_pop(pre + ".pop.tsv", gen=0)
    import csv
    with open(pre + ".stats.tsv") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    st = rows[0]
    mm = Model(10, bits, "1100110011", p_ctrl=p_ctrl)
    per, d = mm.single_mutants(P["r1"][0], P["r2"][0])
    w = mm.site_weights()
    f0 = mm.fit(P["dist"][0]); f = mm.fit(d)
    mine = dict(neigh_better=w[f > f0 + 1e-12].sum(), neigh_neutral=w[np.abs(f - f0) <= 1e-12].sum(),
                neigh_worse=w[f < f0 - 1e-12].sum(), neigh_mean_fitness=(w * f).sum())
    for k, v in mine.items():
        worst = max(worst, abs(float(st[k]) - v))
    nb += 1
print(f"(c) -neigh vs my exact neighbourhood, {nb} genotypes: max abs difference {worst:.2e}")

# (d) mutation and recombination operators from short runs
def gene_tuple(P, k):
    return [(P["r1"][k][i], P["r2"][k][i]) for i in range(10)]

for mode in ["crossover", "free"]:
    pre = os.path.join(out, f"rec_{mode}")
    subprocess.check_call([BIN, "-n", "10", "-bits", "10", "-N", "200", "-mu", "0", "-recomb", "1",
                           "-recomb_mode", mode, "-selection", "0", "-generations", "3", "-dump_freq", "1",
                           "-seed", "7", "-out", pre], stdout=subprocess.DEVNULL)
    P = read_pop(pre + ".pop.tsv")
    ok = 0; nbreak = []
    for g in (1, 2, 3):
        par = {k: v[P["generation"] == g - 1] for k, v in P.items()}
        ch = {k: v[P["generation"] == g] for k, v in P.items()}
        for c in range(len(ch["r1"])):
            a, b = ch["parent1"][c], ch["parent2"][c]
            src = []
            for i in range(10):
                fa = (ch["r1"][c][i] == par["r1"][a][i]) and (ch["r2"][c][i] == par["r2"][a][i])
                fb = (ch["r1"][c][i] == par["r1"][b][i]) and (ch["r2"][c][i] == par["r2"][b][i])
                src.append("A" if fa and not fb else "B" if fb and not fa else "*" if fa else "X")
            s = "".join(src)
            if "X" in s:
                continue
            if mode == "crossover":
                # consistent with a single breakpoint k in 1..9: A...AB...B (with * wildcards)
                okc = any(all(ch_ in ("A*" if i < k else "B*") for i, ch_ in enumerate(s)) for k in range(1, 10))
            else:
                okc = True
            ok += okc
    print(f"(d) recombination {mode}: {ok}/600 children consistent with gene-level {mode}")

pre = os.path.join(out, "mut")
subprocess.check_call([BIN, "-n", "10", "-bits", "10", "-N", "2000", "-mu", "1", "-p_ctrl", "0.2",
                       "-selection", "0", "-generations", "1", "-dump_freq", "1", "-seed", "3",
                       "-out", pre], stdout=subprocess.DEVNULL)
P = read_pop(pre + ".pop.tsv")
par = {k: v[P["generation"] == 0] for k, v in P.items()}
ch = {k: v[P["generation"] == 1] for k, v in P.items()}
nflip = []; ctrl = 0; tot = 0; regs = [0, 0]
for c in range(len(ch["r1"])):
    a = ch["parent1"][c]
    x1 = ch["r1"][c] ^ par["r1"][a]; x2 = ch["r2"][c] ^ par["r2"][a]
    k = sum(bin(int(v)).count("1") for v in np.concatenate([x1, x2]))
    nflip.append(k)
    if ch["n_mut"][c] == 1 and k == 1:
        tot += 1
        ctrl += int(np.any(x1 & 1) or np.any(x2 & 1))
        regs[0 if np.any(x1) else 1] += 1
print(f"(d) mutation: mean flips {np.mean(nflip):.3f} (mu=1; equals mean n_mut minus "
      f"cancellations); single-mutation control-bit fraction {ctrl / tot:.3f} (p_ctrl 0.2), "
      f"R1:R2 = {regs[0]}:{regs[1]}")
