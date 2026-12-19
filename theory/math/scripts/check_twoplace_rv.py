#!/usr/bin/env python3
"""Theorem 4 / Proposition 4.3 of theory/math/idea1_neighbourhoods.md:
competition between two equally fit places A, B with different neighbourhoods
(clonal reproduction), in the toy model theory/toy_twoplace.c.

Genotype: L bits, k = number of ones.  A = 0...0, B = 1...1 (fitness 1),
single mutants 1 - sA (A side) or 1 - sB (B side), others wfar (or
multiplicative if wfar < 0).  Poisson(u) flips per offspring = independent
site flips with p = (1 - exp(-2u/L))/2.  Each side is lumped by k.

For each side: lambda (Perron root of M W), right vector x (class
frequencies), left vector v (reproductive value per genotype, normalised
sum_k x_k v_k = 1), m2 = sum_k x_k v_k^2.
Predictions for P(A wins), start N/2 at A, N/2 at B:
  naive   : 1/(1 + exp(-N sigma)),  sigma = ln(lambda_A/lambda_B)
  RV0     : diffusion for the reproductive-value-weighted frequency P with
            drift sigma P(1-P), variance P(1-P)[(1-P) m2_A + P m2_B]/N,
            started at P0 = v_A(0) / (v_A(0) + v_B(0))  (first attempt; wrong)
  RV      : the same with the ratio (Gillespie variance) correction to the
            drift: [sigma - (m2_A - m2_B)/N] P(1-P)   (Proposition 4.3)
Optionally simulates the toy (path to compiled toy_twoplace as argv[1]).
Usage: python check_twoplace_rv.py [toy_binary reps]
"""
import sys
import subprocess
import numpy as np
from scipy.stats import binom
from scipy.integrate import quad

L, sA, sB = 20, 0.05, 0.5


def side_matrices(u, wfar, s, mult):
    p = (1 - np.exp(-2 * u / L)) / 2
    T = np.zeros((L + 1, L + 1))           # T[k, k'] = P(k -> k')
    for k in range(L + 1):
        pa = binom.pmf(np.arange(k + 1), k, p)          # ones flipped to zero
        pb = binom.pmf(np.arange(L - k + 1), L - k, p)  # zeros flipped to one
        for a_, wa in enumerate(pa):
            for b_, wb in enumerate(pb):
                T[k, k - a_ + b_] += wa * wb
    ks = np.arange(L // 2)                  # one side, k = distance from the peak
    T = T[np.ix_(ks, ks)]                   # leakage to the other side is negligible
    if mult:
        w = (1 - s) ** ks
    else:
        w = np.where(ks == 0, 1.0, np.where(ks == 1, 1 - s, wfar))
    A = T.T * w[None, :]                    # x'_k' = sum_k T[k,k'] w_k x_k
    ev, V = np.linalg.eig(A)
    i = np.argmax(ev.real)
    lam = ev[i].real
    x = np.abs(V[:, i].real); x /= x.sum()
    evl, Vl = np.linalg.eig(A.T)
    v = np.abs(Vl[:, np.argmax(evl.real)].real)
    v /= x @ v
    return lam, x, v, (x * v * v).sum()


def predict(N, u, wfar, mult=False):
    lA, xA, vA, m2A = side_matrices(u, wfar, sA, mult)
    lB, xB, vB, m2B = side_matrices(u, wfar, sB, mult)
    sig = np.log(lA / lB)
    naive = 1 / (1 + np.exp(-N * sig))
    P0 = vA[0] / (vA[0] + vB[0])
    D = lambda q: (1 - q) * m2A + q * m2B
    dm = m2A - m2B
    if abs(dm) < 1e-12:
        g0 = lambda q: np.exp(-2 * N * sig * q / m2A)
        g1 = g0
    else:
        g0 = lambda q: (D(q) / D(0)) ** (2 * N * sig / dm)
        g1 = lambda q: (D(q) / D(0)) ** (2 * N * sig / dm - 2)
    rv0 = quad(g0, 0, P0)[0] / quad(g0, 0, 1)[0]
    rv = quad(g1, 0, P0)[0] / quad(g1, 0, 1)[0]
    return sig, naive, P0, m2A, m2B, rv0, rv


rows = [(100, 0.01, 0.05, False), (300, 0.01, 0.05, False),
        (100, 0.05, 0.05, False), (300, 0.05, 0.05, False),
        (100, 0.1, 0.05, False), (300, 0.1, 0.05, False), (100, 0.2, 0.05, False),
        (100, 0.1, -1, True), (300, 0.1, -1, True), (100, 0.2, -1, True)]
toy = sys.argv[1] if len(sys.argv) > 1 else None
reps = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
print(f"L={L} sA={sA} sB={sB}; clonal (r = 0)")
print(f"{'N':>5} {'u':>5} {'fitness':>8} {'sigma':>9} {'P0':>6} {'m2A':>6} {'m2B':>6} "
      f"{'naive':>6} {'RV0':>6} {'RV':>6} {'sim':>6} {'95% CI':>15}")


def simulate(k):
    N, u, wfar, mult = rows[k]
    out = subprocess.run(["nice", "-n", "10", toy, str(N), str(L), str(u), str(sA), str(sB),
                          str(wfar), "0", str(reps), str(1000 + k)],
                         capture_output=True, text=True).stdout.split("\n")
    return [ln.split("\t")[0] for ln in out if ln]


if toy:
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(2) as ex:
        sims = list(ex.map(simulate, range(len(rows))))
for k, (N, u, wfar, mult) in enumerate(rows):
    sig, naive, P0, m2A, m2B, rv0, rv = predict(N, u, wfar, mult)
    simtxt = ""
    if toy:
        res = sims[k]
        nA = sum(r == "A" for r in res); nn = sum(r in "AB" for r in res)
        ph = nA / nn
        se = np.sqrt(ph * (1 - ph) / nn)
        simtxt = f"{ph:6.3f}  [{ph - 1.96 * se:.3f},{ph + 1.96 * se:.3f}]"
    print(f"{N:5d} {u:5.2f} {'mult' if mult else 'epist':>8} {sig:9.2e} {P0:6.3f} {m2A:6.3f} "
          f"{m2B:6.3f} {naive:6.3f} {rv0:6.3f} {rv:6.3f} {simtxt}", flush=True)
