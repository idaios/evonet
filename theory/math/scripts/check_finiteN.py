#!/usr/bin/env python3
"""Finite-N placement on a plateau (Proposition 2.3 and Section 5 of
idea1_neighbourhoods.md): Wright-Fisher simulations (toy_nn_wf.c) on a
two-level landscape on {0,1}^L, compared with

  uniform : mean of nu over S (Theorem 1, N U -> 0)
  tilt1   : uniform + 2(N-1) U Var_S(nu)               (Prop. 2.3, first order)
  tilt    : E[nu] under pi(g) ~ exp(2(N-1) U nu(g)) on S (Prop. 2.3)
  Perron  : exact infinite-population quasispecies at the same U (Theorem 3)

Usage: python check_finiteN.py TOY_BINARY [N]
"""
import os
import sys
import subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np

toy = sys.argv[1]
N = int(sys.argv[2]) if len(sys.argv) > 2 else 100
L, wlow = 12, 0.8
rng = np.random.default_rng(3)
G = 1 << L
w = np.where(rng.random(G) < 0.6, 1.0, wlow)
S = np.flatnonzero(w == 1.0)
nu_all = np.array([sum(w[g ^ (1 << i)] == w[g] for i in range(L)) / L for g in range(G)])
nu = nu_all[S]
scr = os.environ.get("SCRATCH", "/tmp")
land = os.path.join(scr, "nn_landscape.txt")
np.savetxt(land, w, fmt="%.6f")
g0 = int(S[0])


def apply_M(x, U):
    p = (1 - np.exp(-2 * U / L)) / 2
    y = x.copy()
    idx = np.arange(G)
    for i in range(L):
        y = (1 - p) * y + p * y[idx ^ (1 << i)]
    return y


def perron_nu(U):
    x = np.ones(G) / G
    for _ in range(20000):
        y = apply_M(w * x, U)
        y /= y.sum()
        if np.abs(y - x).sum() < 1e-12:
            break
        x = y
    xs = x[S] / x[S].sum()
    return xs @ nu


def run(U):
    gens = int(max(4e5, 3000 / U))
    out = subprocess.run(["nice", "-n", "10", toy, land, str(L), str(N), str(U), str(gens),
                          str(gens // 10), "10", "7", str(g0), "1.0"],
                         capture_output=True, text=True).stdout.split()
    return float(out[0]), float(out[1])


Us = [0.0003, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3]
with ThreadPoolExecutor(3) as ex:
    sims = list(ex.map(run, Us))
print(f"L={L}, |S|={len(S)}, w(R)={wlow}, N={N}; mean_S nu = {nu.mean():.4f}, Var_S nu = {nu.var():.5f}")
print(f"{'U':>7} {'NU':>6} {'uniform':>8} {'tilt1':>8} {'tilt':>8} {'Perron':>8} {'sim':>8} {'se':>7}")
for U, (m, se) in zip(Us, sims):
    c = 2 * (N - 1) * U
    t = np.exp(c * (nu - nu.max()))
    print(f"{U:7.4f} {N * U:6.2f} {nu.mean():8.4f} {nu.mean() + c * nu.var():8.4f} "
          f"{(t @ nu) / t.sum():8.4f} {perron_nu(U):8.4f} {m:8.4f} {se:7.4f}", flush=True)
