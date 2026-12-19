"""Large-B ("global sign") approximation of the GP map and its accuracy.

Mean-field predictor (Theorem 3): with O = open genes (c_i = 1, a_i != 0) and
D(S) = sum_{j in S} sigma_j,
   D(all) < 0                -> silent
   D(all) > 0 and D(O) > 0   -> attractor = O (fixed point)
   D(all) > 0 and D(O) < 0   -> silent
   otherwise (a tie)         -> undetermined.
Also: exact step-1 law P(s_i(1)=1 | c_i=1, |a_i|=alpha, q repressors) = P(Bin(n alpha,1/2) > q alpha),
and the bits-scaling of the probability that a binding-bit mutation changes d.
"""
import glob
import numpy as np
from scipy.stats import binom
from netdyn_lib import Model, read_pop

rng = np.random.default_rng(6)


def mf_predict(r1, r2, n):
    c = (r1 & 1).astype(bool) & ((r1 >> 1) != 0)
    sg = np.where(r2 & 1, 1, -1)
    Dall = sg.sum(1); DO = (sg * c).sum(1)
    pred = np.full(len(r1), -1, np.int64)       # -1 undetermined; else predicted phenotype int
    O = (c * (1 << np.arange(n))).sum(1)
    pred[Dall < 0] = 0
    ok = (Dall > 0) & (DO > 0); pred[ok] = O[ok]
    pred[(Dall > 0) & (DO < 0)] = 0
    pred[(Dall > 0) & (DO > 0) & (O == 0)] = 0
    return pred, (Dall, DO)


print("== accuracy of the global-sign predictor, random genotypes n=10 ==")
print("bits  P(determined)  P(correct|determined)  P(silent) exact  P(silent) MF-determined")
for bits in [3, 4, 6, 10, 16, 24, 31]:
    m = Model(10, bits)
    r1, r2 = m.random_genotypes(200_000, rng)
    res = m.eval(r1, r2, extra=True)
    pred, _ = mf_predict(r1, r2, 10)
    det = pred >= 0
    corr = (pred[det] == res["pheno"][det]) & (res["period"][det] == 1)
    print(bits, f"{det.mean():.4f} {corr.mean():.4f} {np.mean((res['pheno'] == 0) & (res['period'] == 1)):.4f} "
          f"{np.mean(pred == 0):.4f}")

print("\n== limits: P(silent) and E[#on] when B -> infinity (ties broken by sampling bits=31) ==")
for n in [10, 16]:
    sg = rng.integers(0, 2, (10**6, n)) * 2 - 1; c = rng.integers(0, 2, (10**6, n))
    Dall = sg.sum(1); DO = (sg * c).sum(1)
    print(f"n={n}: P(D_all>0, D_O>0) = {np.mean((Dall > 0) & (DO > 0)):.4f}; P(tie D_all=0 or D_O=0) "
          f"{np.mean((Dall == 0) | (DO == 0)):.4f}; n->inf limit 3/8 = 0.375")

print("\n== exact step-1 law: P(s_i(1) = 1), n=10 ==")
for bits in [4, 10, 31]:
    m = Model(10, bits)
    B = bits - 1
    r1, r2 = m.random_genotypes(100_000, rng)
    # simulate one step from all-ones
    c = r1 & 1; a = r1 >> 1; sg = np.where(r2 & 1, 1, -1); mm = r2 >> 1
    pc = np.vectorize(lambda x: bin(int(x)).count("1"))
    h = np.zeros(len(r1), int)
    for j in range(10):
        h += sg[:, j] * pc(a[:, 0] & mm[:, j])
    sim = np.mean((c[:, 0] == 1) & (h > 0))
    theo = 0.0
    for alpha in range(B + 1):
        pa = binom.pmf(alpha, B, 0.5)
        for q in range(11):
            pq = binom.pmf(q, 10, 0.5)
            theo += pa * pq * binom.sf(q * alpha, 10 * alpha, 0.5) if alpha > 0 else 0.0
    print(f"bits={bits}: simulated {sim:.4f}  exact formula {0.5 * theo:.4f}")

print("\n== bits-scaling of P(binding mutation changes d), p_ctrl = 0, random genotypes n=10 ==")
print("bits  P(nonneutral) all   x(B)   x sqrt(B)   | non-silent genotypes: P   x B   x sqrt B")
for bits in [3, 4, 6, 8, 11, 16, 21, 31]:
    m = Model(10, bits, p_ctrl=0.0)
    w = m.site_weights()
    r1, r2 = m.random_genotypes(600, rng)
    res = m.eval(r1, r2, extra=True)
    pn = np.zeros(600)
    for g in range(600):
        _, d = m.single_mutants(r1[g], r2[g])
        pn[g] = w[d != res["dist"][g]].sum()
    B = bits - 1
    ns = ~((res["pheno"] == 0) & (res["period"] == 1))
    print(bits, f"{pn.mean():.4f} {pn.mean() * B:.3f} {pn.mean() * np.sqrt(B):.3f}   | {pn[ns].mean():.4f} "
          f"{pn[ns].mean() * B:.3f} {pn[ns].mean() * np.sqrt(B):.3f}")

print("\n== global-sign predictor on mutants and recombinants of evolved optima (mu=0.5) ==")
m = Model()
for cond in ["N1000_mu0.5_none", "N1000_mu2_none", "N1000_mu0.5_free"]:
    fs = sorted(glob.glob(f"/mnt/storage/Projects/evonet/results/transmission/{cond}/rep*.pop.tsv"))
    agree = tot = 0; sil_pred = sil_true = both = 0
    for f in fs:
        P = read_pop(f, gen=5000)
        idx = np.nonzero(P["dist"] == 0)[0]
        # recombinants (free) of random pairs
        i = rng.choice(idx, 300); j = rng.choice(idx, 300)
        mask = rng.integers(0, 2, (300, 10)).astype(bool)
        R1 = np.where(mask, P["r1"][j], P["r1"][i]).astype(np.uint32)
        R2 = np.where(mask, P["r2"][j], P["r2"][i]).astype(np.uint32)
        res = m.eval(R1, R2, extra=True)
        pred, _ = mf_predict(R1, R2, 10)
        det = pred >= 0
        agree += np.sum(pred[det] == res["pheno"][det]); tot += det.sum()
        st = (res["pheno"] == 0)
        sil_true += st.sum(); sil_pred += (pred == 0).sum(); both += (st & (pred == 0)).sum()
    print(f"{cond}: recombinants: determined fraction {tot / (300 * len(fs)):.4f}, correct {agree / tot:.4f}; "
          f"silent recombinants {sil_true}, predicted silent {sil_pred}, both {both}")
