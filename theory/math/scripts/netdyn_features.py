"""Dependence of binding-mutation effects on network features at the attractor:
whether the regulator is on at the attractor, whether the target gene is open,
and the attractor margin; and accuracy of the attractor-only margin predictor
(Prop. 4 restricted to the attractor state) for fixed-point genotypes.
"""
import glob
import numpy as np
from netdyn_lib import Model, read_pop, single_detail, fields

rng = np.random.default_rng(12)
m = Model(); n, b = 10, 10


def analyse(R1, R2, label):
    cats = {}
    tp = fp = fn = tn = 0
    for r1, r2 in zip(R1, R2):
        res = m.eval(r1[None], r2[None], extra=True)
        if res["period"][0] != 1:
            continue
        s = int(res["pheno"][0])
        sv = np.array([(s >> i) & 1 for i in range(n)])
        h = fields(m, r1, r2, s)
        det = single_detail(m, r1, r2)
        d0 = res["dist"][0]
        c = r1 & 1
        sig = np.where(r2 & 1, 1, -1)
        a = [(int(r1[i]) >> 1) for i in range(n)]; mm = [(int(r2[j]) >> 1) for j in range(n)]
        for i in range(n):
            for wreg in range(2):
                for k in range(1, b):
                    site = (i * 2 + wreg) * b + k
                    nonneu = det["dist"][site] != d0
                    if wreg == 1:   # R2 binding of regulator j = i, channel k-1
                        j = i; kk = k - 1
                        delta = -sig[j] if (mm[j] >> kk) & 1 else sig[j]   # change of W[i', j] for readers
                        readers = [ii for ii in range(n) if c[ii] and (a[ii] >> kk) & 1]
                        key = f"R2b regulator {'ON' if sv[j] else 'off'} at attractor, {'read' if readers else 'unread'}"
                        # attractor margin predictor: flips some reader at s* iff s*_j = 1 and h crosses 0
                        pred = bool(sv[j]) and any((h[ii] > 0) != (h[ii] + delta > 0) for ii in readers)
                    else:           # R1 binding of target gene i, channel k-1
                        kk = k - 1
                        vk = sum(sig[jj] * ((mm[jj] >> kk) & 1) * sv[jj] for jj in range(n))
                        delta = -vk if (a[i] >> kk) & 1 else vk
                        key = f"R1b target {'open' if c[i] else 'closed'}, v_k(s*) {'!=0' if vk else '=0'}"
                        pred = bool(c[i]) and ((h[i] > 0) != (h[i] + delta > 0))
                    cats.setdefault(key, []).append(nonneu)
                    tp += pred and nonneu; fp += pred and not nonneu; fn += (not pred) and nonneu
                    tn += (not pred) and not nonneu
    print(f"== {label} ==")
    for key in sorted(cats):
        v = np.array(cats[key])
        print(f"  {key}: share of binding sites {len(v) / sum(len(x) for x in cats.values()):.3f}, "
              f"P(changes d) {v.mean():.4f}")
    print(f"  attractor-margin predictor (binding sites): TP {tp} FP {fp} FN {fn} TN {tn}; "
          f"sensitivity {tp / max(1, tp + fn):.3f}, precision {tp / max(1, tp + fp):.3f}")


r1, r2 = m.random_genotypes(20000, rng)
res = m.eval(r1, r2, extra=True)
ns = np.nonzero(~((res["pheno"] == 0) & (res["period"] == 1)))[0][:400]
analyse(r1[ns], r2[ns], "random non-silent genotypes")
sil = np.nonzero((res["pheno"] == 0) & (res["period"] == 1))[0][:200]
analyse(r1[sil], r2[sil], "random silent genotypes")
for cond in ["N1000_mu0.5_none", "N1000_mu0.5_free"]:
    R1, R2 = [], []
    for f in sorted(glob.glob(f"/mnt/storage/Projects/evonet/results/transmission/{cond}/rep*.pop.tsv")):
        P = read_pop(f, gen=5000)
        idx = rng.choice(np.nonzero(P["dist"] == 0)[0], 20, replace=False)
        R1 += list(P["r1"][idx]); R2 += list(P["r2"][idx])
    analyse(np.array(R1), np.array(R2), f"evolved {cond}")
