#!/usr/bin/env python3
"""Exact small-matrix checks of the theorems in theory/math/idea2_transmission.md.

1. Theorem 3: clonal, symmetric mutation. Right Perron vector v of A = D M is
   proportional to w * x (x = stationary frequencies); the spine chain
   P = V^-1 A V / lambda is reversible w.r.t. alpha = x * v.
   Also checks M_mu = sum_k Pois(k; mu) K^k = expm(mu (K - I)).
2. Proposition 4 (aggregation): lumping A with stationary weights keeps lambda
   and the class frequencies, but over-estimates the reproductive value of
   the unfit class when reversion rates are heterogeneous (quenched), and the
   quenched formula is exact in the two-level model.
3. Theorem 5 (Haldane-Muller time course): closed form vs exact infinite-
   population iteration on a multiplicative L-site model, with and without
   back mutation; error of the closed form vs mu.
4. Theorem 6 (recombination kernel): kappa(A) for free and single-crossover
   recombination, by enumeration of evonet's recombine() rules, n = 10.
"""
import itertools

import numpy as np
from scipy.linalg import expm
from scipy.stats import poisson

rng = np.random.default_rng(1)
np.set_printoptions(precision=4, suppress=True)


def perron(A):
    ev, R = np.linalg.eig(A)
    i = np.argmax(ev.real)
    lam = ev[i].real
    evl, L = np.linalg.eig(A.T)
    j = np.argmax(evl.real)
    v = np.abs(R[:, i].real)
    u = np.abs(L[:, j].real)
    u /= u.sum()
    v /= u @ v
    return lam, u, v


# ---------------------------------------------------------------- 1
print("== 1. clonal: RV = w * x, reversible spine (L = 8 sites, random landscape)")
L = 8
G = 2 ** L
pi_site = rng.dirichlet(np.ones(L))           # site-specific hit probabilities
K = np.zeros((G, G))
for g in range(G):
    for s in range(L):
        K[g, g ^ (1 << s)] += pi_site[s]
mu = 0.7
M = sum(poisson.pmf(k, mu) * np.linalg.matrix_power(K, k) for k in range(60))
print("   |M - expm(mu(K-I))|max =", np.abs(M - expm(mu * (K - np.eye(G)))).max())
w = np.exp(-rng.integers(0, 4, G) / 5.0)
A = np.diag(w) @ M                              # parent chosen (D), then mutated (M)
lam, x, v = perron(A)
wx = w * x
print("   max |v / (w x) - const| / const =", np.ptp(v / wx) / np.mean(v / wx))
P = (A * v[None, :]) / (lam * v[:, None])
alpha = x * v
F = alpha[:, None] * P
print("   row sums of spine chain - 1:", np.abs(P.sum(1) - 1).max(),
      "; reversibility |alpha_g P_gh - alpha_h P_hg|max =", np.abs(F - F.T).max())

# ---------------------------------------------------------------- 2
print("\n== 2. aggregation (lumping) of fitness classes, quenched reversion")
# two-level model: class-0 genotype '0' (fitness 1) and m class-1 genotypes j
# (fitness a*wbar...). From 0 an offspring becomes j w.p. e_j; from j it reverts to 0 w.p. r_j,
# otherwise stays j. Everything else neglected.
m = 6
e = np.full(m, 0.01)
r = np.array([0.001, 0.003, 0.01, 0.03, 0.1, 0.3])
w0, w1 = 1.0, np.exp(-1 / 5)
n = m + 1
Mx = np.zeros((n, n))
Mx[0, 0] = 1 - e.sum(); Mx[0, 1:] = e
for j in range(m):
    Mx[1 + j, 0] = r[j]; Mx[1 + j, 1 + j] = 1 - r[j]
wv = np.r_[w0, np.full(m, w1)]
A = np.diag(wv) @ Mx
lam, x, v = perron(A)
cls = np.r_[0, np.ones(m, int)]
xb = np.array([x[cls == a].sum() for a in (0, 1)])
true_mean_v = np.array([(x * v)[cls == a].sum() / xb[a] for a in (0, 1)])
Ab = np.zeros((2, 2))
for a in (0, 1):
    for b in (0, 1):
        Ab[a, b] = (x[cls == a][:, None] * A[np.ix_(cls == a, cls == b)]).sum() / xb[a]
lamb, xbb, vb = perron(Ab)
print(f"   lambda: genotype {lam:.6f}  lumped {lamb:.6f};  class freqs {x[0]:.4f} vs {xbb[0]:.4f}")
print(f"   RV of class 1 / class 0: true (class mean) {true_mean_v[1] / true_mean_v[0]:.4f}"
      f"   lumped {vb[1] / vb[0]:.4f}")
a = w1 / lam
quen = np.sum(x[1:] * (a * r / (1 - a * (1 - r)))) / xb[1]
rbar = np.sum(x[1:] * r) / xb[1]
ann = a * rbar / (1 - a * (1 - rbar))
print(f"   formula v1/v0: quenched E[a r/(1-a(1-r))] = {quen:.4f} ; annealed a rbar/(1-a(1-rbar)) = {ann:.4f}")
# spectral gap check (collapsed reversible chain mixes at least as fast)
A2 = np.diag(wv) @ ((Mx + Mx.T) / 2)        # symmetrised mutation, for the gap statement
lam2, x2, v2 = perron(A2)
P2 = (A2 * v2[None, :]) / (lam2 * v2[:, None]); al2 = x2 * v2
Pb = np.zeros((2, 2))
for a_ in (0, 1):
    for b in (0, 1):
        Pb[a_, b] = (al2[cls == a_][:, None] * P2[np.ix_(cls == a_, cls == b)]).sum() / al2[cls == a_].sum()
gap = 1 - np.sort(np.abs(np.linalg.eigvals(P2)))[-2]
gapb = 1 - np.sort(np.abs(np.linalg.eigvals(Pb)))[-2]
print(f"   spectral gap of the spine chain: genotype {gap:.4f} <= collapsed {gapb:.4f}")

# ---------------------------------------------------------------- 3
print("\n== 3. Haldane-Muller time course: closed form vs exact infinite population")


def clone_series(Ls, s, mu, T, back=True):
    """mean fitness of a clone, L sites, site effect s (multiplicative), mutation:
    Poisson(mu) hits among (Ls + Lneutral) sites; hits on deleterious sites flip them
    (back mutation possible if back=True). State: number k of deleterious sites hit."""
    Ltot = 200
    p = Ls / Ltot                          # prob a mutation hits a deleterious site
    kmax = Ls
    # per mutation transition on k: k -> k+1 w.p. p (Ls-k)/Ls, k -> k-1 w.p. p k/Ls
    Q = np.zeros((kmax + 1, kmax + 1))
    for k in range(kmax + 1):
        up = p * (Ls - k) / Ls
        dn = p * k / Ls if back else 0.0
        if k < kmax: Q[k, k + 1] = up
        if k > 0: Q[k, k - 1] = dn
        Q[k, k] = 1 - up - dn if back else 1 - up
    if not back:
        Q[:, :] = 0
        for k in range(kmax + 1):
            up = p * (Ls - k) / Ls
            if k < kmax: Q[k, k + 1] = up
            Q[k, k] = 1 - up
    Mk = expm(mu * (Q - np.eye(kmax + 1)))
    wk = (1 - s) ** np.arange(kmax + 1)
    xk = np.zeros(kmax + 1); xk[0] = 1.0
    out = []
    for _ in range(T):
        out.append(xk @ wk)
        xk = (xk * wk) @ Mk
        xk /= xk.sum()
    return np.array(out), mu * p


T = 100
for mu in (0.5, 2.0):
    wa, Ua = clone_series(40, 0.05, mu, T)       # many mild
    wb, Ub = clone_series(20, 0.5, mu, T)        # fewer severe
    Lex = np.cumsum(np.log(wa / wb))             # exact log odds after t+1 generations
    tau = np.arange(T)
    Lcf = np.cumsum(Ub * (1 - (1 - 0.5) ** tau) - Ua * (1 - (1 - 0.05) ** tau))
    wa0, _ = clone_series(40, 0.05, mu, T, back=False)
    wb0, _ = clone_series(20, 0.5, mu, T, back=False)
    Lnb = np.cumsum(np.log(wa0 / wb0))
    for t in (1, 5, 20, 50, 100):
        print(f"   mu={mu}: t={t:3d} share(mild) exact {1/(1+np.exp(-Lex[t-1])):.4f}  "
              f"closed form {1/(1+np.exp(-Lcf[t-1])):.4f}  exact w/o back mutation {1/(1+np.exp(-Lnb[t-1])):.4f}")
    lam_a = wa[-1]; lam_b = wb[-1]
    print(f"   mu={mu}: long-run growth exact ln(lam_A/lam_B) = {np.log(lam_a / lam_b):+.5f}; "
          f"Haldane-Muller U_B - U_A = {Ub - Ua:+.5f}")

# equal U, different severity: finite limit of the log odds
wa, Ua = clone_series(20, 0.05, 0.5, 400, back=False)
wb, Ub = clone_series(20, 0.5, 0.5, 400, back=False)
Lex = np.log(wa / wb).sum()
print(f"   equal U, no back mutation: exact L(400) = {Lex:.4f}; predicted U[E(1-s)/s]_A - [..]_B = "
      f"{Ua * (0.95 / 0.05 - 0.5 / 0.5):.4f}  (finite: mild wins by a head start, not a growth rate)")

# ---------------------------------------------------------------- 4
print("\n== 4. recombination eigenvalues kappa(A) (prob. that all genes of A come from the focal)")
n = 10


def kappa(A, mode):
    if mode == "free":
        return 0.5 ** len(A)
    tot = 0.0
    for k in range(1, n):                    # crossover point uniform 1..n-1
        tot += 0.5 * all(i < k for i in A) + 0.5 * all(i >= k for i in A)   # focal as p1 / p2
    return tot / (n - 1)


for A in ([3], [0], [9], [2, 3], [0, 9], [1, 4], [1, 2, 3]):
    span = max(A) - min(A)
    print(f"   A={A}: free {kappa(A, 'free'):.4f}  crossover {kappa(A, 'cross'):.4f}  "
          f"formula 1/2 - span/(2(n-1)) = {0.5 - span / (2 * (n - 1)):.4f}")
pairs = list(itertools.combinations(range(n), 2))
print(f"   mean over gene pairs: free {np.mean([kappa(p, 'free') for p in pairs]):.4f}, "
      f"crossover {np.mean([kappa(p, 'cross') for p in pairs]):.4f}")
# empirical check of the ANOVA eigen-relation with a random pairwise function, product mate law
vals = 4
f2 = rng.normal(size=(vals, vals))
f2 -= f2.mean(0, keepdims=True); f2 -= f2.mean(1, keepdims=True)   # pure interaction, zero means
i, j = 2, 7
g = rng.integers(0, vals, n)
for mode in ("free", "cross"):
    acc = 0.0
    R = 200000
    for _ in range(R):
        h = rng.integers(0, vals, n)
        if mode == "free":
            take = rng.integers(0, 2, n).astype(bool)
        else:
            k = rng.integers(1, n)
            take = (np.arange(n) < k) if rng.random() < 0.5 else (np.arange(n) >= k)
        c = np.where(take, g, h)
        acc += f2[c[i], c[j]]
    print(f"   Monte Carlo E[f(child)]/f(g) for pure (2,7) interaction, {mode}: "
          f"{acc / R / f2[g[i], g[j]]:.3f} (theory {kappa([i, j], mode):.3f})")
