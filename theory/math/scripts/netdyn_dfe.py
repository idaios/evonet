"""Single-mutation effects (exact, all 2*n*bits mutants, weighted as in mutate()):
distribution of Delta d, neutrality decomposed into W-neutral / trajectory-neutral /
attractor-neutral / fitness-neutral, fixed point -> cycle switches, by site class;
for random genotypes stratified by distance d and for evolved genotypes
(results/transmission pop dumps, generation 5000).
"""
import glob
import numpy as np
from netdyn_lib import Model, read_pop, single_detail, site_class

rng = np.random.default_rng(3)
m = Model()
w = m.site_weights()
cls = site_class(m)
CL = ["R1b", "R2b", "R1c", "R2c"]


def spectrum(R1, R2, d0, per0):
    """aggregate over genotypes (equal weight per genotype)"""
    G = len(R1)
    acc = dict(dd=np.zeros(21), wn=0., tn=0., an=0., fn=0., cyc_in=0., cyc_out=0.,
               by=dict((c, np.zeros(4)) for c in CL), nu=np.zeros(G), pdel=np.zeros(G), pben=np.zeros(G),
               mf=np.zeros(G), sil=0., big=0.)
    for g in range(G):
        r = single_detail(m, R1[g], R2[g])
        dd = r["dist"] - d0[g]
        acc["dd"] += np.bincount(dd + 10, weights=w, minlength=21)
        acc["wn"] += w[r["wsame"] == 1].sum()
        acc["tn"] += w[r["tsame"] == 1].sum()
        acc["an"] += w[r["asame"] == 1].sum()
        acc["fn"] += w[dd == 0].sum()
        if per0[g] == 1:
            acc["cyc_in"] += w[r["period"] > 1].sum()
        else:
            acc["cyc_out"] += w[r["period"] == 1].sum()
        for c in CL:
            k = cls == c
            wk = w[k] / w[k].sum()
            acc["by"][c] += [wk[dd[k] == 0].sum(), wk[dd[k] > 0].sum(), wk[dd[k] < 0].sum(),
                             wk[r["wsame"][k] == 1].sum()]
        acc["nu"][g] = w[dd == 0].sum()
        acc["pdel"][g] = w[dd > 0].sum()
        acc["pben"][g] = w[dd < 0].sum()
        acc["mf"][g] = (w * m.fit(r["dist"])).sum()
    for k in ["dd", "wn", "tn", "an", "fn"]:
        acc[k] = acc[k] / G
    acc["by"] = {c: v / G for c, v in acc["by"].items()}
    acc["cyc_in"] /= max(1, np.sum(per0 == 1)); acc["cyc_out"] /= max(1, np.sum(per0 > 1))
    return acc


def report(name, acc, G, d0):
    dd = acc["dd"]
    nz = {k - 10: round(v, 4) for k, v in enumerate(dd) if v > 5e-5 and k != 10}
    print(f"{name}: G={G} P(fit-neutral)={acc['fn']:.4f} [W-neutral {acc['wn']:.4f}, traj-neutral {acc['tn']:.4f},"
          f" attractor-neutral {acc['an']:.4f}] P(del)={acc['pdel'].mean():.4f} P(ben)={acc['pben'].mean():.4f}"
          f" P(->cycle|fixed)={acc['cyc_in']:.4f}")
    print("    Delta d (prob):", nz)
    print("    by class [neutral, del, ben, W-neutral]:",
          {c: np.round(v, 3).tolist() for c, v in acc["by"].items()})
    if G > 5:
        print(f"    neutrality nu: mean {acc['nu'].mean():.4f} sd {acc['nu'].std():.4f}; "
              f"mean mutant fitness / own fitness {np.mean(acc['mf'] / m.fit(d0)):.4f}")


# ---------- random genotypes stratified by d ----------
print("=== RANDOM genotypes, n=10 bits=10 p_ctrl=0.01, by distance d ===")
pool = {d: [] for d in range(11)}
need = {d: 400 for d in range(11)}
for it in range(40):
    r1, r2 = m.random_genotypes(200_000, rng)
    per, d = m.eval(r1, r2)
    for k in range(11):
        idx = np.nonzero(d == k)[0][: max(0, need[k] - len(pool[k]))]
        pool[k] += [(r1[i], r2[i], per[i]) for i in idx]
    if all(len(pool[k]) >= need[k] for k in range(11)):
        break
rows = []
for k in range(11):
    if not pool[k]:
        continue
    R1 = np.array([x[0] for x in pool[k]]); R2 = np.array([x[1] for x in pool[k]])
    per0 = np.array([x[2] for x in pool[k]]); d0 = np.full(len(R1), k)
    acc = spectrum(R1, R2, d0, per0)
    report(f"random d={k}", acc, len(R1), d0)
    rows.append((k, acc["fn"], acc["pdel"].mean(), acc["pben"].mean(),
                 np.sum(acc["dd"][11:] * np.arange(1, 11)) / max(1e-12, acc["dd"][11:].sum()),
                 np.sum(acc["dd"][:10] * np.arange(10, 0, -1)) / max(1e-12, acc["dd"][:10].sum())))
print("d  P(neutral) P(del) P(ben) E[dd|del] E[|dd| | ben]")
for r in rows:
    print(" ".join(f"{x:.4f}" if isinstance(x, float) else str(x) for x in r))

# ---------- evolved genotypes ----------
print("\n=== EVOLVED genotypes (results/transmission, generation 5000) ===")
for cond in ["N1000_mu0.05_none", "N1000_mu0.5_none", "N1000_mu2_none",
             "N1000_mu0.05_free", "N1000_mu0.5_free", "N1000_mu2_free",
             "N1000_mu0.05_crossover", "N1000_mu0.5_crossover", "N1000_mu2_crossover"]:
    R1, R2, D, PER = [], [], [], []
    for f in sorted(glob.glob(f"/mnt/storage/Projects/evonet/results/transmission/{cond}/rep*.pop.tsv")):
        P = read_pop(f, gen=5000)
        idx = rng.choice(len(P["r1"]), 30, replace=False)
        R1.append(P["r1"][idx]); R2.append(P["r2"][idx]); D.append(P["dist"][idx]); PER.append(P["period"][idx])
    R1, R2, D, PER = map(np.concatenate, (R1, R2, D, PER))
    for dsel in [0, 1]:
        k = D == dsel
        if k.sum() < 3:
            continue
        acc = spectrum(R1[k], R2[k], D[k], PER[k])
        report(f"{cond} d={dsel}", acc, int(k.sum()), D[k])
