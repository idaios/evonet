"""Test of the 're-randomised binding' (annealed) theory of recombination failure.
Within a population at mu >= 0.5, binding bits are near neutral-diversity saturation, so the
overlaps |a_i & m_j| between genes inherited from different parents are close to random.
Prediction: P(recombinant has d != 0) ~ P_ann(c, sigma) = probability that a network with
the recombinant's control bits and signs but random binding bits *between* parental blocks
fails. We compute a simple upper-level version: fully random binding bits given (c, sigma),
and a refined one that keeps within-parent binding and re-draws only the cross-parent overlaps
(implemented by replacing parent B's binding bits with those of a random unrelated d=0 individual
of another run -- 'hybrid' control). Also the dependence on the number of repressors among
the on-target genes.
"""
import glob
import numpy as np
from netdyn_lib import Model, read_pop

rng = np.random.default_rng(8)
m = Model()
tgt = np.array([1, 1, 0, 0, 1, 1, 0, 0, 1, 1], bool)


def annealed_fail(c, sg, draws=40):
    """P(d != 0) when (c, sigma) are kept and binding bits are uniform random"""
    G = draws
    a = rng.integers(0, 1 << 9, (G, 10)).astype(np.uint32)
    mm = rng.integers(0, 1 << 9, (G, 10)).astype(np.uint32)
    r1 = (a << 1) | c.astype(np.uint32)[None]
    r2 = (mm << 1) | sg.astype(np.uint32)[None]
    _, d = m.eval(r1, r2)
    return np.mean(d != 0)


for cond in ["N1000_mu0.5_none", "N1000_mu2_none", "N1000_mu0.5_free", "N1000_mu0.05_none"]:
    obs, ann, nrep = [], [], []
    for f in sorted(glob.glob(f"/mnt/storage/Projects/evonet/results/transmission/{cond}/rep*.pop.tsv")):
        P = read_pop(f, gen=5000)
        idx = np.nonzero(P["dist"] == 0)[0]
        for _ in range(40):
            i, j = rng.choice(idx, 2, replace=False)
            mask = rng.integers(0, 2, 10).astype(bool)
            r1 = np.where(mask, P["r1"][j], P["r1"][i]).astype(np.uint32)
            r2 = np.where(mask, P["r2"][j], P["r2"][i]).astype(np.uint32)
            _, d = m.eval(r1[None], r2[None])
            obs.append(d[0] != 0)
            c = r1 & 1; sg = r2 & 1
            ann.append(annealed_fail(c, sg))
            nrep.append(int(np.sum(tgt & (sg == 0))))
    obs, ann, nrep = map(np.array, (obs, ann, nrep))
    print(f"{cond}: observed P(recombinant d!=0) {obs.mean():.4f}; annealed (random binding given c,sigma) "
          f"{ann.mean():.4f}")
    for k in range(0, 4):
        s = nrep == k
        if s.sum() > 10:
            print(f"    on-target repressors in recombinant = {k}: n={s.sum()}, observed {obs[s].mean():.4f}, "
                  f"annealed {ann[s].mean():.4f}")

print("\nannealed failure probability for c = target pattern, as a function of the number r of repressors"
      " among the 6 on-target genes (closed genes: random signs):")
for r in range(0, 5):
    vals = []
    for t in range(300):
        sg = np.ones(10, int)
        on = np.nonzero(tgt)[0]
        sg[rng.choice(on, r, replace=False)] = 0
        sg[~tgt] = rng.integers(0, 2, 4)
        vals.append(annealed_fail(tgt.astype(int), sg, draws=40))
    print(f"  r={r}: P(fail) = {np.mean(vals):.4f}")
