"""Structure of the genotype->phenotype map over uniformly random genotypes
(the simulator's -init random): fixed points vs cycles, the silent attractor,
distance distribution, transients, step-1 statistics, scaling in n and bits.
"""
import numpy as np
from netdyn_lib import Model

rng = np.random.default_rng(2)


def target_for(n):
    return ("1100" * 8)[:n]


def summary(n, bits, G, cycle_detail=False):
    m = Model(n, bits, target_for(n))
    r1, r2 = m.random_genotypes(G, rng)
    res = m.eval(r1, r2, extra=True)
    per, d, ph, tr = res["period"], res["dist"], res["pheno"], res["trans"]
    open_ = (r1 & 1).sum(1)
    out = dict(n=n, bits=bits, p_fixed=np.mean(per == 1), p_silent=np.mean((ph == 0) & (per == 1)),
               mean_period_cyc=per[per > 1].mean() if (per > 1).any() else np.nan,
               mean_trans=tr.mean(), mean_d=d.mean(), mean_on=np.mean([bin(int(x)).count("1") for x in ph[:20000]]))
    if cycle_detail:
        out["period_hist"] = np.bincount(per)[:13] / G
        out["d_hist"] = np.bincount(d, minlength=n + 1) / G
        out["d_hist_fixed"] = np.bincount(d[per == 1], minlength=n + 1) / (per == 1).sum()
        out["trans_hist"] = np.bincount(tr)[:10] / G
        out["p_silent_given_open"] = [np.mean(ph[open_ == k] == 0) if (open_ == k).any() else np.nan
                                      for k in range(n + 1)]
        out["dbest_mean_cyc"] = res["dbest"][per > 1].mean()
        out["dworst_mean_cyc"] = d[per > 1].mean()
    return out


print("== n=10, bits=10, target 1100110011, 10^6 random genotypes ==")
o = summary(10, 10, 1_000_000, cycle_detail=True)
for k, v in o.items():
    print(k, np.round(v, 4) if isinstance(v, np.ndarray) else (round(v, 4) if isinstance(v, float) else v))

print("\n== scaling: n x bits (2*10^5 genotypes each) ==")
print("n bits p_fixed p_silent mean_d mean_on mean_trans mean_period_cyc")
for n in [4, 6, 8, 10, 12, 16]:
    for bits in [3, 4, 6, 10, 16, 31]:
        o = summary(n, bits, 200_000)
        print(n, bits, *[f"{o[k]:.4f}" for k in ["p_fixed", "p_silent", "mean_d", "mean_on", "mean_trans",
                                                 "mean_period_cyc"]])
