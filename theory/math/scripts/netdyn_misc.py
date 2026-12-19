"""Miscellaneous checks for network_dynamics.md:
 1. Exact expected W-neutral fraction for random genotypes (Prop. 3) vs enumeration of sites.
 2. P(d = 0) for random genotypes vs the large-B formula 2^-n P(D(V)>0, D(T)>0).
 3. Derrida sensitivity lambda at the attractor (random vs evolved genotypes).
 4. Neutral diversity: within-population pairwise differences at binding bits vs
    the two-allele coalescent formula H = 2Nu/(1+4Nu) per site.
 5. Self-activation and overlap sizes |a_i & m_j| in evolved populations (clonal vs sexual).
 6. All-activator networks: attractor = set of genes reachable from a directed cycle of the
    support graph (Prop. 5), checked on random all-activator genotypes.
 7. Step-1 law with a large sample.
"""
import glob
import numpy as np
from scipy.stats import binom
from netdyn_lib import Model, read_pop

rng = np.random.default_rng(10)
m = Model()
n, B = 10, 9
pc = np.vectorize(lambda x: bin(int(x)).count("1"))
tgt = np.array([1, 1, 0, 0, 1, 1, 0, 0, 1, 1], bool)

# 1. W-neutral fraction
r1, r2 = m.random_genotypes(3000, rng)
from netdyn_lib import single_detail
w = m.site_weights()
emp = np.mean([w[single_detail(m, r1[g], r2[g])["wsame"] == 1].sum() for g in range(3000)])
p = m.p_ctrl
theo = (1 - p) * (0.25 + 0.5 * 0.5 * 0.5 ** n + 0.5 * 0.75 ** n)
print(f"1. W-neutral fraction, random genotypes: empirical {emp:.4f}; formula (1-p)[1/4 + 2^-(n+2) + (3/4)^n/2] "
      f"= {theo:.4f} (control-bit terms O(p 2^-B) omitted)")

# 2. P(d=0)
r1, r2 = m.random_genotypes(4_000_000, rng)
_, d = m.eval(r1, r2)
sg = rng.integers(0, 2, (10**6, n)) * 2 - 1
Dall = sg.sum(1); DT = sg[:, tgt].sum(1)
print(f"2. P(d=0) random genotypes: {np.mean(d == 0):.2e}; large-B 2^-n P(D(V)>0,D(T)>0) = "
      f"{np.mean((Dall > 0) & (DT > 0)) / 2 ** n:.2e}; with ties counted 1/2: "
      f"{np.mean(((Dall > 0) + 0.5 * (Dall == 0)) * ((DT > 0) + 0.5 * (DT == 0))) / 2 ** n:.2e}")


# 3. Derrida sensitivity at the attractor
def derrida(R1, R2):
    lam = []
    for a1, a2 in zip(R1, R2):
        Wm = m.W(a1, a2)
        hist, t0, _ = m.trajectory(a1, a2)
        s = hist[t0]
        f0 = (Wm @ s > 0).astype(int)
        tot = 0
        for j in range(n):
            s2 = s.copy(); s2[j] ^= 1
            tot += np.sum((Wm @ s2 > 0).astype(int) != f0)
        lam.append(tot / n * n / n)   # mean number of genes changed per single flip
    return np.mean(lam)


r1, r2 = m.random_genotypes(3000, rng)
res = m.eval(r1, r2, extra=True)
sil = (res["pheno"] == 0) & (res["period"] == 1)
print(f"3. Derrida lambda (mean # genes whose next state changes after one gene flip, at the attractor): "
      f"random all {derrida(r1, r2):.3f}, random non-silent {derrida(r1[~sil], r2[~sil]):.3f}")
for cond in ["N1000_mu0.5_none", "N1000_mu0.5_free"]:
    P = read_pop(sorted(glob.glob(f"/mnt/storage/Projects/evonet/results/transmission/{cond}/rep*.pop.tsv"))[0], gen=5000)
    print(f"   evolved {cond}: {derrida(P['r1'][:300], P['r2'][:300]):.3f}")

# 4. neutral diversity
print("4. within-population mean pairwise differences (binding bits | control bits) vs coalescent prediction")
for cond in ["N1000_mu0.05_none", "N1000_mu0.5_none", "N1000_mu2_none", "N1000_mu0.05_free", "N1000_mu0.5_free",
             "N1000_mu2_free", "N1000_mu0.5_crossover"]:
    mu = float(cond.split("_mu")[1].split("_")[0])
    hb, hc = [], []
    for f in sorted(glob.glob(f"/mnt/storage/Projects/evonet/results/transmission/{cond}/rep*.pop.tsv")):
        P = read_pop(f, gen=5000)
        X = np.concatenate([P["r1"], P["r2"]], 1)
        i = rng.integers(0, len(X), 400); j = rng.integers(0, len(X), 400)
        k = i != j
        x = X[i[k]] ^ X[j[k]]
        hb.append(np.mean(pc(x >> 1).sum(1))); hc.append(np.mean((x & 1).sum(1)))
    u = mu * (1 - p) / (2 * n * B); Nu = 1000 * u
    Hb = 2 * Nu / (1 + 4 * Nu)
    uc = mu * p / (2 * n); Nc = 1000 * uc
    print(f"   {cond}: binding {np.mean(hb):.1f} (pred {2 * n * B * Hb:.1f}); control {np.mean(hc):.2f} "
          f"(pred if the 4 closed genes' sign bits are neutral: {4 * 2 * Nc / (1 + 4 * Nc):.2f})")

# 5. self-activation / overlap structure
print("5. on-target genes: mean |a_i & m_i| (self), mean |a_i & m_j| over on-target j != i (cross); "
      "P(self-activating) ; random expectation 2.25, P = 0.925*1/2")
for cond in ["N1000_mu0.5_none", "N1000_mu2_none", "N1000_mu0.5_free", "N1000_mu2_free", "N1000_mu0.5_crossover"]:
    selfo, cross, sa = [], [], []
    for f in sorted(glob.glob(f"/mnt/storage/Projects/evonet/results/transmission/{cond}/rep*.pop.tsv")):
        P = read_pop(f, gen=5000)
        a = P["r1"] >> 1; mm = P["r2"] >> 1; s_ = P["r2"] & 1
        on = np.nonzero(tgt)[0]
        for i in on:
            selfo.append(pc(a[:, i] & mm[:, i]).mean())
            sa.append(np.mean((pc(a[:, i] & mm[:, i]) > 0) & (s_[:, i] == 1)))
            for j in on:
                if j != i:
                    cross.append(pc(a[:, i] & mm[:, j]).mean())
    print(f"   {cond}: self {np.mean(selfo):.2f}, cross {np.mean(cross):.2f}, P(self-activating) {np.mean(sa):.3f}")

# 6. all-activator networks: attractor = genes reachable from a cycle of the support graph
bad = 0; tot = 0
for t in range(20000):
    nn = rng.integers(2, 11)
    mm_ = Model(nn, int(rng.integers(2, 8)), "1" * nn)
    a1, a2 = mm_.random_genotypes(1, rng)
    a2 = a2 | np.uint32(1)            # all activators
    per, dist = mm_.eval(a1, a2)
    res_ = mm_.eval(a1, a2, extra=True)
    # support graph j -> i iff c_i and a_i & m_j != 0
    A = np.zeros((nn, nn), bool)
    for i in range(nn):
        for j in range(nn):
            A[i, j] = bool(a1[0, i] & 1) and ((int(a1[0, i]) >> 1) & (int(a2[0, j]) >> 1)) != 0
    # nodes reachable from a cycle: iterate S <- N+(S) from all nodes (greatest fixed point)
    S = np.ones(nn, bool)
    for _ in range(nn + 1):
        S = (A[:, S].any(1))
    pred = int(sum(1 << i for i in range(nn) if S[i]))
    tot += 1
    bad += (res_["period"][0] != 1) or (res_["pheno"][0] != pred) or (res_["trans"][0] > nn)
print(f"6. all-activator networks (random n, bits): attractor == greatest fixed point of the support graph, "
      f"period 1, transient <= n: violations {bad}/{tot}")

# 7. step-1 law, larger sample
for bits in [10]:
    mm_ = Model(10, bits); Bb = bits - 1
    a1, a2 = mm_.random_genotypes(1_000_000, rng)
    c = a1[:, 0] & 1; a = a1[:, 0] >> 1; sg = np.where(a2 & 1, 1, -1); mb = a2 >> 1
    h = np.zeros(len(a1), int)
    for j in range(10):
        x = a & mb[:, j]
        cnt = np.zeros(len(x), int)
        for k in range(Bb):
            cnt += (x >> k) & 1
        h += sg[:, j] * cnt
    sim = np.mean((c == 1) & (h > 0))
    theo = 0.5 * sum(binom.pmf(al, Bb, .5) * binom.pmf(q, 10, .5) * binom.sf(q * al, 10 * al, .5)
                     for al in range(1, Bb + 1) for q in range(11))
    print(f"7. step-1 law bits={bits}: simulated {sim:.4f} +- {np.sqrt(sim * (1 - sim) / 1e6):.4f}, formula {theo:.4f}")
