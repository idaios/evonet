"""Exhaustive enumeration of every genotype for small (n, bits): attractor types,
distance distribution, neutral sets (level sets of d) and their connected components
under single-bit mutations, neutrality by d, exact checks of the propositions
(all-activator networks are cycle-free; control-bit lower bound on P(del) at d = 0;
large-B structure of optima), pairwise epistasis over all genotypes and pairs (L <= 18).
"""
import sys
import numpy as np
from netdyn_lib import Model, _lib

CASES = [(2, 3, "10"), (2, 4, "10"), (3, 3, "110"), (2, 6, "10"), (3, 4, "110"), (4, 3, "1100")]
if len(sys.argv) > 1:
    CASES = [c for c in CASES if f"{c[0]},{c[1]}" in sys.argv[1:]]

for n, bits, tgt in CASES:
    m = Model(n, bits, tgt, p_ctrl=0.01)
    L = m.L
    T = 1 << L
    d, per = m.enumerate_all()
    g = np.arange(T, dtype=np.int64)
    print(f"\n===== n={n} bits={bits} target={tgt}: {T} genotypes =====")
    print("P(fixed point)", round(float(np.mean(per == 1)), 5), " period hist", np.bincount(per)[:8] / T)
    print("d distribution", np.round(np.bincount(d, minlength=n + 1) / T, 5))
    # silent: attractor 0 <=> fixed with d = #on genes in target, and pheno 0; recompute pheno cheaply via sampling check
    # --- control bits and signs per genotype
    c = np.zeros((T, n), bool); sg = np.zeros((T, n), bool)
    for i in range(n):
        c[:, i] = (g >> ((2 * i) * bits)) & 1
        sg[:, i] = (g >> ((2 * i + 1) * bits)) & 1
    allact = sg.all(1)
    print("all-activator genotypes: fraction", round(float(allact.mean()), 4),
          " max period among them", int(per[allact].max()), " (Prop.: must be 1)")
    tmask = np.array([ch == "1" for ch in tgt])
    opt = d == 0
    OeqT = (c == tmask[None]).all(1)
    print("optima: fraction", float(opt.mean()), " of which open set == target-on set:",
          round(float(OeqT[opt].mean()), 4))
    # --- neighbourhoods
    w = m.site_weights()
    nu = np.zeros(T); pdel = np.zeros(T); pben = np.zeros(T)
    for b in range(L):
        dn = d[g ^ (1 << b)].astype(int)
        # enumeration bit b corresponds to gene i=b//(2*bits), region (b//bits)%2, bit b%bits:
        # same layout as site index, so weight w[b]
        nu += w[b] * (dn == d); pdel += w[b] * (dn > d); pben += w[b] * (dn < d)
    print("d : mean neutrality (weighted), P(del), P(ben); count")
    for k in range(n + 1):
        sel = d == k
        if sel.any():
            print(f"  {k}: {nu[sel].mean():.4f} {pdel[sel].mean():.4f} {pben[sel].mean():.4f}  {int(sel.sum())}")
    lb = (m.p_ctrl / (2 * n)) * tmask.sum()
    print(f"min P(del) over optima {pdel[opt].min():.5f} >= bound p_ctrl|T|/(2n) = {lb:.5f}:",
          bool(pdel[opt].min() >= lb - 1e-12))
    # --- neutral sets and components
    comp = np.empty(T, np.uint32)
    nc = _lib.nd_level_components(L, d, comp)
    print("connected components of level sets:", nc)
    for k in range(n + 1):
        sel = d == k
        if not sel.any():
            continue
        roots, sizes = np.unique(comp[sel], return_counts=True)
        print(f"  d={k}: |level set| {int(sel.sum())}, components {len(roots)}, largest {sizes.max()} "
              f"({sizes.max() / sel.sum():.4f}); singletons {int((sizes == 1).sum())}")
    # --- epistasis (all pairs), small L only
    if L <= 18:
        W2 = np.outer(w, w); np.fill_diagonal(W2, 0); W2 /= W2.sum()
        for k in [0, 1]:
            sel = np.nonzero(d == k)[0]
            me = 0.0; pdd = 0.0; edd = 0.0; syn = 0.0; ant = 0.0; nn = 0.0; nnd = 0.0
            for x in range(L):
                dx = d[sel ^ (1 << x)].astype(int)
                for y in range(x + 1, L):
                    dy = d[sel ^ (1 << y)].astype(int)
                    dxy = d[sel ^ (1 << x) ^ (1 << y)].astype(int)
                    e = dxy - dx - dy + k
                    wt = 2 * W2[x, y]
                    me += wt * e.mean()
                    bb = (dx > k) & (dy > k)
                    pdd += wt * bb.mean(); edd += wt * (e * bb).mean()
                    syn += wt * ((e > 0) & bb).mean(); ant += wt * ((e < 0) & bb).mean()
                    nb = (dx == k) & (dy == k)
                    nn += wt * nb.mean(); nnd += wt * (nb & (dxy > k)).mean()
            print(f"epistasis at d={k}: mean e {me:.4f}; del x del: P {pdd:.4f}, mean e {edd / pdd:.4f}, "
                  f"syn {syn / pdd:.3f} ant {ant / pdd:.3f}; neutral x neutral -> del {nnd / nn:.4f}")
