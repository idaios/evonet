"""Pairwise epistasis (all site pairs, exact) and the k-mutation curve E[d_k]
(Kondrashov curvature), for evolved optima and random genotypes, n=10 bits=10.

e_xy = d_xy - d_x - d_y + d_0 ;  log-fitness epistasis eps = -e_xy / s  (p = 1).
e > 0: synergistic (double mutant worse than multiplicative), e < 0: antagonistic.
"""
import glob
import numpy as np
from netdyn_lib import Model, read_pop

rng = np.random.default_rng(4)
m = Model()
w = m.site_weights()
L = m.L
W2 = np.outer(w, w); np.fill_diagonal(W2, 0); W2 /= W2.sum()
iu = np.triu_indices(L, 1)


def pair_stats(R1, R2, d0s):
    acc = np.zeros(12)
    for r1, r2, d0 in zip(R1, R2, d0s):
        _, d1 = m.single_mutants(r1, r2)
        _, dd = m.double_mutants(r1, r2)
        dx = d1[:, None]; dy = d1[None, :]
        e = dd - dx - dy + d0
        delx, dely = dx > d0, dy > d0
        neux, neuy = dx == d0, dy == d0
        bb = delx & dely; nn = neux & neuy; nd = (neux & dely) | (delx & neuy)
        wt = W2
        acc[0] += (wt * e).sum()                                    # mean e, random pair
        acc[1] += wt[bb].sum(); acc[2] += (wt * e)[bb].sum()          # del x del
        acc[3] += (wt * (e > 0))[bb].sum(); acc[4] += (wt * (e < 0))[bb].sum()
        acc[5] += wt[nn].sum(); acc[6] += (wt * (dd > d0))[nn].sum()  # neutral x neutral -> del
        acc[7] += (wt * (dd < d0))[nn].sum()
        # sign epistasis: x deleterious on d0 but beneficial on background y (dxy < dy), y not neutral-only
        sx = delx & (dd < dy); sy = dely & (dd < dx)
        acc[8] += (wt * (sx | sy)).sum()
        acc[9] += (wt * (sx & sy)).sum()                               # reciprocal
        acc[10] += (wt * e)[nd].sum(); acc[11] += wt[nd].sum()
    G = len(R1)
    a = acc / G
    return dict(mean_e=a[0], P_dd=a[1], mean_e_dd=a[2] / max(a[1], 1e-15), frac_syn_dd=a[3] / max(a[1], 1e-15),
                frac_ant_dd=a[4] / max(a[1], 1e-15), P_nn=a[5], P_nn_del=a[6] / max(a[5], 1e-15),
                P_nn_ben=a[7] / max(a[5], 1e-15), P_sign=a[8], P_recip=a[9], mean_e_nd=a[10] / max(a[11], 1e-15))


def kcurve(R1, R2, K=40, reps=200):
    """E[d] after k random mutations (exactly k, operator of mutate()), k = 0..K."""
    cw = np.cumsum(w)
    out = np.zeros(K + 1)
    for r1, r2 in zip(R1, R2):
        a1 = np.repeat(r1[None], reps, 0).copy(); a2 = np.repeat(r2[None], reps, 0).copy()
        _, d = m.eval(a1, a2); out[0] += d.mean()
        for k in range(1, K + 1):
            sites = np.searchsorted(cw, rng.random(reps) * cw[-1])
            i = sites // (2 * m.bits); wh = (sites // m.bits) % 2; b = sites % m.bits
            for t in range(reps):
                (a1 if wh[t] == 0 else a2)[t, i[t]] ^= np.uint32(1 << int(b[t]))
            _, d = m.eval(a1, a2); out[k] += d.mean()
    return out / len(R1)


sets = {}
for cond in ["N1000_mu0.05_none", "N1000_mu0.5_none", "N1000_mu2_none", "N1000_mu0.5_free", "N1000_mu0.5_crossover"]:
    R1, R2 = [], []
    for f in sorted(glob.glob(f"/mnt/storage/Projects/evonet/results/transmission/{cond}/rep*.pop.tsv")):
        P = read_pop(f, gen=5000)
        idx = np.nonzero(P["dist"] == 0)[0]
        idx = rng.choice(idx, 4, replace=False)
        R1.append(P["r1"][idx]); R2.append(P["r2"][idx])
    sets["evolved " + cond] = (np.concatenate(R1), np.concatenate(R2), 0)
for dsel in [0, 1, 3, 5]:
    got1, got2 = [], []
    while len(got1) < 40:
        r1, r2 = m.random_genotypes(200_000, rng)
        _, d = m.eval(r1, r2)
        idx = np.nonzero(d == dsel)[0][: 40 - len(got1)]
        got1 += list(r1[idx]); got2 += list(r2[idx])
    sets[f"random d={dsel}"] = (np.array(got1), np.array(got2), dsel)

print("pairwise epistasis in d (e>0 synergistic); pairs weighted by the mutation operator")
for name, (R1, R2, d0) in sets.items():
    st = pair_stats(R1, R2, np.full(len(R1), d0))
    print(name, {k: round(float(v), 5) for k, v in st.items()})

print("\nk-mutation curve E[d_k] (k = 0..40, step 5 shown) and second differences")
for name, (R1, R2, d0) in sets.items():
    if not (name.startswith("evolved") or name == "random d=0"):
        continue
    c = kcurve(R1[:20], R2[:20])
    print(name, "E[d_k]:", np.round(c[::5], 3), " k=1..4:", np.round(c[1:5], 4))
    lw = np.log(np.mean([np.exp(-c[k] / m.s) for k in range(1)], 0))  # placeholder, d-curve suffices for p=1
    sec = c[2:] - 2 * c[1:-1] + c[:-2]
    print("    mean 2nd diff k=1..10:", round(float(sec[:10].mean()), 5), " k=10..40:", round(float(sec[10:].mean()), 5))
