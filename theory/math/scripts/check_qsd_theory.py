#!/usr/bin/env python3
"""Checks of Theorem 5 (plateau quasi-stationary distribution) in
theory/math/idea1_neighbourhoods.md.

SSWM dynamics on a plateau S (largest connected component of the middle level
of a random three-level landscape on {0,1}^L).  Time unit: one neutral
substitution per neutral neighbour (rate U K(g,g') with K = 1/L, rescaled).
Upward exits are fixed at relative rate eps = kappa (beneficial fixation
probability relative to neutral).  Sub-generator Q = A - eps diag(b), with A
the neutral-walk generator and b(g) the number of fitter neighbours.

  (i)   identity        E_nu[b] = -lambda_max(Q) / eps
  (ii)  first order     E_nu[b] = mean b - eps <b~, (-A)^+ b~>/|S| + O(eps^2)
  (iii) strong killing  E_nu[b] <= -lambda_Dir(B) / eps,  B = {g : b(g) = 0}
  (iv)  from the uniform start, survivors' mean b, E_t[b], is non-increasing,
        with d/dt E_t[b] at t = 0 equal to -eps Var_unif(b)
Usage: python check_qsd_theory.py [seed]
"""
import sys
import numpy as np
from scipy.linalg import eigh

L = 11
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
rng = np.random.default_rng(seed)
n = 1 << L
level = rng.choice([0, 1, 2], size=n, p=[0.30, 0.69, 0.01])
seen = np.zeros(n, bool)
best = []
for v in range(n):
    if level[v] != 1 or seen[v]:
        continue
    comp, stack = [], [v]
    seen[v] = True
    while stack:
        x = stack.pop()
        comp.append(x)
        for i in range(L):
            y = x ^ (1 << i)
            if level[y] == 1 and not seen[y]:
                seen[y] = True
                stack.append(y)
    if len(comp) > len(best):
        best = comp
S = np.array(sorted(best))
idx = {x: k for k, x in enumerate(S)}
m = len(S)
b = np.array([sum(level[x ^ (1 << i)] == 2 for i in range(L)) for x in S], float)
A = np.zeros((m, m))
for k, x in enumerate(S):
    for i in range(L):
        y = x ^ (1 << i)
        if y in idx:
            A[k, idx[y]] = 1.0
    A[k, k] = -A[k].sum()
evA, vecA = eigh(A)
bt = b - b.mean()
# <b~, (-A)^+ b~>/|S| via the spectral decomposition (drop the zero mode)
coef = vecA.T @ bt
sel = evA < -1e-9
G1 = (coef[sel] ** 2 / (-evA[sel])).sum() / m
print(f"|S| = {m}, mean b = {b.mean():.4f}, Var b = {b.var():.4f}, "
      f"P(b=0) = {(b == 0).mean():.3f}, spectral gap of A = {-evA[sel].max():.4f}")
print(f"first-order coefficient <b~,(-A)^+ b~>/|S| = {G1:.4f}")

Bmask = b == 0
AB = A[np.ix_(Bmask, Bmask)]
lamD = eigh(AB, eigvals_only=True)[-1]
print(f"Dirichlet eigenvalue of A on B = {{b = 0}}: {lamD:.5f}\n")
print(f"{'eps':>8} {'E_nu[b]':>10} {'-lam/eps':>10} {'1st order':>10} {'err1':>9} {'bound(iii)':>11}")
for eps in [0.001, 0.002, 0.004, 0.008, 0.1, 1, 10, 100]:
    Q = A - eps * np.diag(b)
    ev, vec = eigh(Q)
    nu = np.abs(vec[:, -1]); nu /= nu.sum()
    Eb = nu @ b
    fo = b.mean() - eps * G1
    print(f"{eps:8.3f} {Eb:10.5f} {-ev[-1] / eps:10.5f} {fo:10.5f} {abs(Eb - fo):9.2e} "
          f"{-lamD / eps:11.5f}")

print("\n(iv) survivors' mean b from the uniform start, eps = 1")
eps = 1.0
Q = A - eps * np.diag(b)
ev, vec = eigh(Q)
c = vec.T @ np.ones(m)
cb = vec.T @ b
prev = np.inf
ok = True
ts = np.concatenate([[0, 1e-4], np.geomspace(1e-3, 1e3, 25)])
for t in ts:
    e = np.exp(ev * t)
    Et = (c * e) @ cb / ((c * e) @ c)
    ok &= Et <= prev + 1e-12
    prev = Et
    if t in (0, 1e-4) or abs(np.log10(t) % 1) < 1e-9:
        print(f"  t = {t:8.4g}: E_t[b] = {Et:.5f}")
d0 = (((c * np.exp(ev * 1e-6)) @ cb / ((c * np.exp(ev * 1e-6)) @ c)) - b.mean()) / 1e-6
print(f"  monotone non-increasing: {ok};  numerical dE/dt at 0 = {d0:.4f}, -eps Var(b) = {-eps * b.var():.4f}")
nu = np.abs(vec[:, -1]); nu /= nu.sum()
print(f"  QSD value E_nu[b] = {nu @ b:.5f}")
