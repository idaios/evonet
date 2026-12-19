"""Recombination between evolved parents of equal d (exact over all 2^n free-recombination
masks and all n-1 crossover points), as a function of parental similarity; within and
between populations; plus random d=0 pairs.
"""
import glob
import itertools
import numpy as np
from netdyn_lib import Model, read_pop

rng = np.random.default_rng(5)
m = Model()
n = m.n
MASKS = np.array(list(itertools.product([0, 1], repeat=n)), bool)          # free: 1 = from B
XO = np.array([[i >= k for i in range(n)] for k in range(1, n)], bool)      # crossover: genes >= k from B


def recombinants(a1, a2, b1, b2, masks):
    r1 = np.where(masks, b1[None], a1[None]).astype(np.uint32)
    r2 = np.where(masks, b2[None], a2[None]).astype(np.uint32)
    return m.eval(r1, r2)


def pair_summary(A, B, dA):
    """A, B: (r1, r2). returns P(same d) and mean fitness ratio for free and crossover"""
    out = []
    for masks in (MASKS, XO):
        per, d = recombinants(A[0], A[1], B[0], B[1], masks)
        out += [np.mean(d == dA), np.mean(m.fit(d)) / m.fit(dA), np.mean(d == 6)]
    return out


def hamming(A, B):
    x = np.concatenate([A[0] ^ B[0], A[1] ^ B[1]])
    return sum(bin(int(v)).count("1") for v in x), int(np.sum((A[0] != B[0]) | (A[1] != B[1])))


conds = ["N1000_mu0.05_none", "N1000_mu0.5_none", "N1000_mu2_none", "N1000_mu0.05_free", "N1000_mu0.5_free",
         "N1000_mu2_free", "N1000_mu0.05_crossover", "N1000_mu0.5_crossover", "N1000_mu2_crossover"]
pops = {}
for c in conds:
    pops[c] = [read_pop(f, gen=5000) for f in sorted(glob.glob(
        f"/mnt/storage/Projects/evonet/results/transmission/{c}/rep*.pop.tsv"))]

print("cond | within-population pairs, both d=0: P(same d) free, fit ratio free, P(silent) free, "
      "P(same) xo, fit ratio xo, P(silent) xo | mean bit Hamming, mean #genes differing")
allrows = []
for c in conds:
    rows = []
    for P in pops[c]:
        idx = np.nonzero(P["dist"] == 0)[0]
        for _ in range(30):
            i, j = rng.choice(idx, 2, replace=False)
            A = (P["r1"][i], P["r2"][i]); B = (P["r1"][j], P["r2"][j])
            h, gd = hamming(A, B)
            rows.append(pair_summary(A, B, 0) + [h, gd])
    rows = np.array(rows)
    allrows.append(rows)
    print(c, np.round(rows.mean(0), 4))

print("\nbetween populations (independent runs, same condition), both d=0:")
for c in conds:
    rows = []
    for _ in range(300):
        p, q = rng.choice(len(pops[c]), 2, replace=False)
        i = rng.choice(np.nonzero(pops[c][p]["dist"] == 0)[0]); j = rng.choice(np.nonzero(pops[c][q]["dist"] == 0)[0])
        A = (pops[c][p]["r1"][i], pops[c][p]["r2"][i]); B = (pops[c][q]["r1"][j], pops[c][q]["r2"][j])
        h, gd = hamming(A, B)
        rows.append(pair_summary(A, B, 0) + [h, gd])
    print(c, np.round(np.mean(rows, 0), 4))

print("\nrandom d=0 genotypes (independent), pairs:")
pool = []
while len(pool) < 400:
    r1, r2 = m.random_genotypes(500_000, rng)
    _, d = m.eval(r1, r2)
    pool += [(r1[i], r2[i]) for i in np.nonzero(d == 0)[0]]
rows = []
for t in range(0, 400, 2):
    rows.append(pair_summary(pool[t], pool[t + 1], 0) + list(hamming(pool[t], pool[t + 1])))
print("random d=0", np.round(np.mean(rows, 0), 4))

print("\nwithin-population P(same d) [free] by number of genes differing (pooled over conditions):")
R = np.concatenate(allrows)
for gd in range(0, 11):
    k = R[:, 7] == gd
    if k.sum() >= 20:
        print(gd, int(k.sum()), round(R[k, 0].mean(), 4), round(R[k, 3].mean(), 4))
