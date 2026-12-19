#!/usr/bin/env python3
"""Checks of Theorem 3 (exact effective kernel) and Corollary 3.3 (first-order
expansion with Poisson mutation) of theory/math/idea1_neighbourhoods.md.

Infinite-population mutation-selection balance on {0,1}^L with evonet's
mutation operator: Poisson(U) uniformly placed bit flips per offspring, i.e.
M = exp(U(K - I)), which equals independent flips of every site with
probability p = (1 - exp(-2U/L))/2 (Lemma 1).

Landscape: a fraction of genotypes have the top fitness w0 = 1 (set S),
the others uniform on [0.3, 0.97] (set R).

Checks
 1. M = exp(U(K-I)) equals the independent-site kernel (to machine precision).
 2. x_S (exact Perron vector of MW restricted to S) is the Perron vector of
    the symmetric effective kernel H(lambda); E_x[h] = lambda/w0 >= mean_S h.
 3. Error of the draft's first-order formula A = K_SS + U K_SR Phi K_RS
    (Bernoulli mutation) and of the corrected A' = K_SS + U K_SR (Phi + I/2) K_RS:
    under Poisson mutation the first error is O(U), the second O(U^2).
Usage: python check_qs_exact.py
"""
import numpy as np
from scipy.linalg import expm, eigh

rng = np.random.default_rng(1)
L = 10
G = 1 << L
w = np.where(rng.random(G) < 0.35, 1.0, rng.uniform(0.3, 0.97, G))
w0 = 1.0
S = np.flatnonzero(w == w0)
R = np.flatnonzero(w < w0)
ham = np.array([[bin(a ^ b).count("1") for b in range(G)] for a in range(G)])
K = (ham == 1) / L


def Mpoisson(U):
    p = (1 - np.exp(-2 * U / L)) / 2
    return p ** ham * (1 - p) ** (L - ham)


U = 0.3
print("1. max |expm(U(K-I)) - independent-site kernel| =",
      np.abs(expm(U * (K - np.eye(G))) - Mpoisson(U)).max())


def perron_sym(B):
    vals, vecs = eigh(B)
    v = np.abs(vecs[:, -1])
    return vals[-1], v


def exact(U):
    M = Mpoisson(U)
    sw = np.sqrt(w)
    lam, y = perron_sym(sw[:, None] * M * sw[None, :])  # W^1/2 M W^1/2
    x = y / sw                                           # right Perron vector of MW
    x /= x.sum()
    return M, lam, x


print("\n2. exact effective kernel")
for U in [0.05, 0.3, 1.0]:
    M, lam, x = exact(U)
    xS = x[S] / x[S].sum()
    sR = np.sqrt(w[R])
    inner = np.linalg.inv(lam * np.eye(len(R)) - sR[:, None] * M[np.ix_(R, R)] * sR[None, :])
    H = M[np.ix_(S, S)] + (M[np.ix_(S, R)] * sR) @ inner @ (sR[:, None] * M[np.ix_(R, S)])
    rho, v = perron_sym(H)
    v /= v.sum()
    h = H.sum(1)
    print(f"  U={U}: |x_S - Perron(H)|_1 = {np.abs(xS - v).sum():.2e};  rho(H) = {rho:.6f}, "
          f"lambda/w0 = {lam:.6f};  E_x[h] = {xS @ h:.6f} >= mean_S h = {h.mean():.6f}")

print("\n3. first-order expansions (L1 error of x_S)")
KSS, KSR, KRS = K[np.ix_(S, S)], K[np.ix_(S, R)], K[np.ix_(R, S)]
Phi = np.diag(w[R] / (w0 - w[R]))
B_draft = KSR @ Phi @ KRS
B_corr = KSR @ (Phi + 0.5 * np.eye(len(R))) @ KRS
_, x0 = perron_sym(KSS); x0 /= x0.sum()
print(f"{'U':>8} {'order0':>10} {'draft':>10} {'corrected':>10} {'r0':>6} {'rd':>6} {'rc':>6}")
prev = None
for U in [0.08, 0.04, 0.02, 0.01, 0.005]:
    _, _, x = exact(U)
    xS = x[S] / x[S].sum()
    _, xd = perron_sym(KSS + U * B_draft); xd /= xd.sum()
    _, xc = perron_sym(KSS + U * B_corr); xc /= xc.sum()
    e = np.array([np.abs(xS - x0).sum(), np.abs(xS - xd).sum(), np.abs(xS - xc).sum()])
    rs = "".join(f"{p / q:6.2f} " for p, q in zip(prev, e)) if prev is not None else ""
    print(f"{U:8.4f} {e[0]:10.2e} {e[1]:10.2e} {e[2]:10.2e} {rs}")
    prev = e
_, _, x = exact(0.05)
xS = x[S] / x[S].sum()
nu = KSS.sum(1)
q = K[S] @ w
print(f"\n  U=0.05: E_x[nu] = {xS @ nu:.4f} vs mean_S nu = {nu.mean():.4f} "
      f"(order-0 limit mu_1(K_SS) = {perron_sym(KSS)[0]:.4f});  E_x[q] = {xS @ q:.4f} vs {q.mean():.4f}")
