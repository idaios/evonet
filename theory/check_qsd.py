#!/usr/bin/env python3
"""Numerical check of Result 1c (theory/theory.md): a monomorphic population
that has not yet left a fitness plateau S is distributed as the
quasi-stationary distribution (QSD) nu of the neutral walk killed at the
beneficial exits, and E_nu[b] = -lambda/kappa <= mean_S(b).

Random landscape on {0,1}^L with three fitness levels; S = the largest
connected component of the middle level. SSWM dynamics (per-site mutation
rate mu/L, population size N, selection coefficient s):
  neutral neighbour   rate (mu/L) * N * (1/N)       = mu/L
  beneficial neighbour rate (mu/L) * N * pi(s)      ~ (mu/L) * kappa
  deleterious ignored (pi ~ 0 for N s >> 1).
Gillespie simulation of many populations started uniformly on S; the
positions of the survivors at time t are compared with nu.
Usage: python3 theory/check_qsd.py [seed]
"""
import sys
import numpy as np

L, N, s, mu = 12, 1000, 0.05, 1.0
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
rng = np.random.default_rng(seed)
n = 1 << L
level = rng.choice([0, 1, 2], size=n, p=[0.30, 0.6965, 0.0035])

# largest connected component of level 1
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

pi = (1 - np.exp(-2 * s)) / (1 - np.exp(-2 * N * s))
kappa = N * pi                    # beneficial fixation relative to neutral
A = np.zeros((m, m))
for k, x in enumerate(S):
    for i in range(L):
        y = x ^ (1 << i)
        if y in idx:
            A[k, idx[y]] += mu / L
    A[k, k] -= A[k].sum()
M = A - np.diag(kappa * (mu / L) * b)      # symmetric sub-generator
evals, evecs = np.linalg.eigh(M)
lam = evals[-1]
nu = np.abs(evecs[:, -1])
nu /= nu.sum()

Eb_nu = nu @ b
print(f"|S| = {m}, kappa = N*pi = {kappa:.1f}, mean b on S = {b.mean():.3f}")
print(f"QSD: E_nu[b] = {Eb_nu:.4f};  -lambda/(kappa*mu/L) = {-lam / (kappa * mu / L):.4f}  (identity)")
print(f"fraction of S with b = 0: {np.mean(b == 0):.3f};  QSD mass on b = 0: {nu[b == 0].sum():.3f}")

# Gillespie: R populations from uniform on S; record survivors at time T
R = 20000
T = 3.0 / (-lam)                 # about e^-3 of the QSD mass survives
pos = rng.integers(0, m, R)
t = np.zeros(R)
alive = np.ones(R, bool)
nbrs = [[idx[x ^ (1 << i)] for i in range(L) if (x ^ (1 << i)) in idx] for x in S]
rate_n = np.array([len(v) for v in nbrs]) * mu / L
rate_b = kappa * (mu / L) * b
final = np.full(R, -1)
for r in range(R):
    k, tt = pos[r], 0.0
    while True:
        tot = rate_n[k] + rate_b[k]
        dt = rng.exponential(1 / tot)
        if tt + dt > T:
            final[r] = k
            break
        tt += dt
        if rng.random() < rate_b[k] / tot:
            break                   # left the plateau upward
        k = nbrs[k][rng.integers(len(nbrs[k]))]
surv = final[final >= 0]
emp = np.bincount(surv, minlength=m) / len(surv)
print(f"simulation: {len(surv)}/{R} survivors at T = {T:.0f}")
print(f"  survivors' mean b = {b[surv].mean():.4f} (QSD {Eb_nu:.4f}, uniform {b.mean():.4f})")
# distribution over exit counts b (|S| states are too many for a direct comparison)
for v in range(int(b.max()) + 1):
    print(f"  b = {v}: survivors {np.mean(b[surv] == v):.3f}  QSD {nu[b == v].sum():.3f}  "
          f"uniform {np.mean(b == v):.3f}")
