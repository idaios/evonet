#!/usr/bin/env python3
"""Numerical check of the neighbourhood-quality result (theory/theory.md, Result 1).

Infinite-population mutation-selection balance on the hypercube {0,1}^L:
    x' = M W x / norm,   M = (1-u) I + u K,   K = single-bit-flip kernel (1/L each)
The equilibrium is the Perron vector of M W. Let S be the genotypes of top
fitness w0 and R the rest. The claim:

  x restricted to S  ~  Perron vector of  A(u) = K_SS + u * K_SR diag(w_h/(w0-w_h)) K_RS
                         + O(u^2)

so at order 1 only neutral connectivity matters (van Nimwegen et al. 1999),
and at order u genotypes gain weight through off-network neighbours h, each
weighted by phi(h) = w_h / (w0 - w_h): nearly neutral neighbours count most.

The script compares the exact x_S with the order-0 and order-1 predictions
for decreasing u: the order-0 error should shrink like u, the order-1 error
like u^2.

Usage: python theory/check_neutral_eigen.py   (needs numpy and scipy)
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

rng = np.random.default_rng(1)
L = 12
G = 1 << L

# random landscape: 35% of genotypes are top fitness (w0 = 1), the rest lower
w = np.where(rng.random(G) < 0.35, 1.0, rng.uniform(0.3, 0.97, G))
w0 = 1.0
S = np.flatnonzero(w == w0)
R = np.flatnonzero(w < w0)

rows, cols = [], []
for g in range(G):
    for b in range(L):
        rows.append(g)
        cols.append(g ^ (1 << b))
K = sp.csr_matrix((np.full(len(rows), 1.0 / L), (rows, cols)), shape=(G, G))


def perron(A):
    vals, vecs = spla.eigs(A, k=1, which="LR")
    v = np.abs(np.real(vecs[:, 0]))
    return v / v.sum()


def restrict(v):
    s = v[S]
    return s / s.sum()


KSS = K[S][:, S]
KSR = K[S][:, R]
KRS = K[R][:, S]
phi = sp.diags(w[R] / (w0 - w[R]))
x0 = perron(KSS)                                   # order-0 prediction
q = np.asarray(K @ w).ravel()                      # mean single-mutant fitness q(g)

print(f"L={L}, |S|={len(S)}, |R|={len(R)}")
print(f"{'u':>8} {'err order0':>12} {'err order1':>12} {'ratio0':>8} {'ratio1':>8}  cor(x_S, q)")
prev = None
for u in [0.2, 0.1, 0.05, 0.025, 0.0125]:
    M = (1 - u) * sp.identity(G) + u * K
    x = restrict(perron(M @ sp.diags(w)))
    x1 = perron(KSS + u * (KSR @ phi @ KRS))
    e0, e1 = np.abs(x - x0).sum(), np.abs(x - x1).sum()
    # among genotypes of S, does the equilibrium weight follow the
    # neighbourhood quality q(g)?
    c = np.corrcoef(x, q[S])[0, 1]
    r0 = f"{prev[0] / e0:8.2f}" if prev else " " * 8
    r1 = f"{prev[1] / e1:8.2f}" if prev else " " * 8
    print(f"{u:8.4f} {e0:12.3e} {e1:12.3e} {r0} {r1}  {c:6.3f}")
    prev = (e0, e1)

# population vs a uniform sample of S (the monomorphic-limit null):
# mean neighbourhood quality
u = 0.05
x = restrict(perron(((1 - u) * sp.identity(G) + u * K) @ sp.diags(w)))
print(f"\nmean q(g): population (u={u}) {x @ q[S]:.4f}   uniform on S {q[S].mean():.4f}")
