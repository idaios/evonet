"""Two regions ('phases') of the optimal neutral set N_0 at n=10, bits=10:
closed-off (every off-target gene closed) vs open-repressed (some off-target gene open and kept
off by its inputs). Uniform measure on N_0 = random genotypes conditioned on d = 0."""
import numpy as np
from netdyn_lib import Model
m = Model(); w = m.site_weights(); rng = np.random.default_rng(11)
tgt = np.array([1, 1, 0, 0, 1, 1, 0, 0, 1, 1], bool)
R1, R2 = [], []
while len(R1) < 3000:
    r1, r2 = m.random_genotypes(1_000_000, rng)
    _, d = m.eval(r1, r2)
    k = np.nonzero(d == 0)[0]
    R1 += list(r1[k]); R2 += list(r2[k])
R1 = np.array(R1[:3000]); R2 = np.array(R2[:3000])
nopen = (R1[:, ~tgt] & 1).sum(1)
nrep = (1 - (R2[:, tgt] & 1)).sum(1)
nu = np.array([w[m.single_mutants(R1[g], R2[g])[1] == 0].sum() for g in range(3000)])
print("uniform on N_0: P(#open off-target genes = k):", np.round(np.bincount(nopen, minlength=5) / 3000, 3))
for k in range(5):
    s = nopen == k
    if s.sum():
        print(f"  open off-target = {k}: mean neutrality {nu[s].mean():.4f}, P(del) {1 - nu[s].mean():.4f}")
print("uniform on N_0: P(#repressors among on-target genes = r):", np.round(np.bincount(nrep, minlength=7) / 3000, 3))
for r in range(7):
    s = (nrep == r) & (nopen == 0)
    if s.sum() > 10:
        print(f"  closed-off phase, r = {r}: mean neutrality {nu[s].mean():.4f} (n={s.sum()})")
