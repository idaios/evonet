#!/usr/bin/env python3
"""Two equally fit clones (results/compete, read only): observed shares vs
 (P0) one-generation transmission m (sign only),
 (P1) closed-form Haldane-Muller time course (Theorem 5): multiplicative effects,
      no back mutation, deleterious count Poisson(U), U = mu * p_worse, spectrum from
      the exact single-mutant class distribution (idea2_dfe),
 (P2) the draft's prediction from runs of each network alone,
 (P3) Feynman-Kac spine (Theorem 2; infinite N, exact): share = c_t(A) / (c_t(A) + c_t(B)).
Inputs (scratch): dfe_cands.tsv, fk_compete.tsv, pairs.json.
"""
import json
import numpy as np

SCR = "/tmp/claude-1000/s/172599738201/scratchpad/mathB"
C = "/mnt/storage/Projects/evonet/results/compete"
MU, S = 0.5, 5.0
TIMES = [2, 5, 10, 20, 50, 100]


def table(p):
    with open(p) as f:
        h = f.readline().rstrip("\n").split("\t")
        return h, np.array([[float(x) for x in l.split("\t")] for l in f if l.strip()])


h, dfe = table(f"{SCR}/dfe_cands.tsv")
m = dfe[:, [h.index(f"m{d}") for d in range(11)]]
dd = dfe[:, [h.index(f"dd{d}") for d in range(11)]]
hf, fk = table(f"{SCR}/fk_compete.tsv")
fkc = {int(r[0]): r for r in fk}
lagcols = {int(c[1:]): j for j, c in enumerate(hf) if c.startswith("c") and c[1:].isdigit()}
pairs = json.load(open(f"{SCR}/pairs.json"))
sv = 1 - np.exp(-np.arange(11) / S)          # selection coefficient of class d vs class 0


def L_hm(i, j, t):
    """log odds of i vs j after t generations, closed form (Theorem 5)."""
    tot = 0.0
    for tau in range(1, t):
        g = lambda k: MU * np.sum(m[k, 1:] * (1 - (1 - sv[1:]) ** tau))
        tot += g(j) - g(i)
    return tot


summ = [l.rstrip("\n").split("\t") for l in open(f"{C}/summary.tsv")][1:]
print("pair type     U_A    U_B   Es_A  Es_B | one-gen | share t=100: obs  HM  alone  FK")
rows = []
for q, (i, j) in enumerate(pairs):
    UA, UB = MU * m[i, 1:].sum(), MU * m[j, 1:].sum()
    EsA = (m[i, 1:] * sv[1:]).sum() / m[i, 1:].sum()
    EsB = (m[j, 1:] * sv[1:]).sum() / m[j, 1:].sum()
    one = np.log(float(summ[q][3]) / float(summ[q][4]))
    obs, alone = float(summ[q][7]), float(summ[q][9])
    hm = 1 / (1 + np.exp(-L_hm(i, j, 100)))
    fkA, fkB = fkc[i][lagcols[100]], fkc[j][lagcols[100]]
    fks = fkA / (fkA + fkB)
    rows.append((summ[q][0], obs, hm, alone, fks))
    print(f"{q:2d} {summ[q][0]:8s} {UA:.3f} {UB:.3f} {EsA:.3f} {EsB:.3f} | {one:+.4f} | {obs:.3f} {hm:.3f} {alone:.3f} {fks:.3f}")

conf = [k for k, r in enumerate(rows) if r[0] == "conflict"]
for name, col in (("HM closed form", 2), ("alone runs", 3), ("FK spine", 4)):
    o = np.array([rows[k][1] for k in conf]); p = np.array([rows[k][col] for k in conf])
    print(f"conflict pairs, {name}: mean obs {o.mean():.3f} pred {p.mean():.3f}; "
          f"RMS error {np.sqrt(np.mean((o - p) ** 2)):.3f}; corr {np.corrcoef(o, p)[0, 1]:.3f}")

print("\nmean share of the higher-m network in conflict pairs over time (draft obs: "
      ".502 .503 .488 .420 .233 .159)")
for t in TIMES:
    hm = np.mean([1 / (1 + np.exp(-L_hm(*pairs[k], t))) for k in conf])
    f = []
    for k in conf:
        i, j = pairs[k]
        cA = fkc[i][lagcols[t]] if t in lagcols else np.nan
        cB = fkc[j][lagcols[t]] if t in lagcols else np.nan
        f.append(cA / (cA + cB))
    print(f"t={t:3d}  HM {hm:.3f}  FK {np.nanmean(f):.3f}")

# epistasis among deleterious mutations: P(double mutant in class 0) vs product
print("\nepistasis check: P(double mutant class 0) observed vs m0^2 (multiplicative-in-class null)")
r = dd[:, 0] / m[:, 0] ** 2
print(f"  ratio mean {r.mean():.4f}, min {r.min():.4f}, max {r.max():.4f}")
# class additivity: expected d of double mutant vs 2*E[d] single
Ed1 = (m * np.arange(11)).sum(1); Ed2 = (dd * np.arange(11)).sum(1)
print(f"  E[d] double / (2 E[d] single): mean {np.mean(Ed2 / (2 * Ed1)):.3f}")
