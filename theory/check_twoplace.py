#!/usr/bin/env python3
"""Two equally fit places, A with mild and B with severe single mutants: where
does a population end up? Compares simulations (theory/toy_twoplace.c) with:

  * Result 1a (monomorphic): no preference, P(A wins) = 1/2;
  * the mutant-cloud prediction: each place is a quasispecies with growth rate
    lambda = Perron root of M W over Hamming classes (exact, infinite N); the
    two places compete like genotypes with selection coefficient
    sigma = ln(lambda_A / lambda_B), so from frequency 1/2 a haploid
    Wright-Fisher population fixes A with probability 1 / (1 + exp(-N sigma));
  * the small-u approximation sigma ~ (u^2 / L) [(1 - sA)/sA - (1 - sB)/sB];
  * with recombination (rate r, free, within a place): lambda is the mean
    fitness at the equilibrium of the deterministic recursion over Hamming
    classes. Mutant positions are exchangeable in an infinite population, so
    two random parents with k and j mutations share Hypergeometric(L, k, j) of
    them and the class space is closed under recombination.

A second table uses multiplicative fitness (no epistasis): (1 - s)^k for k
mutations. Recombination then leaves the mutation load unchanged (linkage
equilibrium), so the preference for the mild place must not depend on r.

Usage: python3 theory/check_twoplace.py [reps] [jobs]
"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.linalg import expm

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "toy_twoplace")
L, SA, SB, WFAR = 20, 0.05, 0.5, 0.05


def fitness_classes(s, n, mult):
    if mult:
        return (1.0 - s) ** np.arange(n)
    w = np.full(n, WFAR)
    w[0], w[1] = 1.0, 1.0 - s
    return w


def growth_rate(u, s, mult=False):
    """Perron root of M W for one place alone, classes k = 0..L ones."""
    k = np.arange(L + 1)
    F = np.zeros((L + 1, L + 1))          # one random flip: column k -> row k -/+ 1
    F[k[1:] - 1, k[1:]] = k[1:] / L
    F[k[:-1] + 1, k[:-1]] = (L - k[:-1]) / L
    M = expm(u * (F - np.eye(L + 1)))     # Poisson(u) flips
    w = fitness_classes(s, L + 1, mult)
    return max(abs(np.linalg.eigvals(M @ np.diag(w))))


def recomb_kernel(K):
    """R[k, j, m] = P(offspring has m mutations | parents with k and j), free recombination."""
    from scipy.stats import binom, hypergeom
    R = np.zeros((K + 1, K + 1, 2 * K + 1))
    for k in range(K + 1):
        for j in range(K + 1):
            for o in range(min(k, j) + 1):
                po = hypergeom.pmf(o, L, k, j)
                if po == 0:
                    continue
                a = binom.pmf(np.arange(k - o + 1), k - o, 0.5)
                b = binom.pmf(np.arange(j - o + 1), j - o, 0.5)
                c = np.convolve(a, b)
                R[k, j, o:o + len(c)] += po * c
    return R


def growth_rate_recomb(u, s, r, K=8, iters=20000, mult=False):
    """Equilibrium mean fitness of one place with free recombination at rate r."""
    k = np.arange(L + 1)
    F = np.zeros((L + 1, L + 1))
    F[k[1:] - 1, k[1:]] = k[1:] / L
    F[k[:-1] + 1, k[:-1]] = (L - k[:-1]) / L
    M = expm(u * (F - np.eye(L + 1)))[:K + 1, :K + 1]
    w = fitness_classes(s, K + 1, mult)
    R = recomb_kernel(K)
    x = np.zeros(K + 1)
    x[0] = 1.0
    for _ in range(iters):
        y = x * w
        wbar = y.sum()
        y /= wbar
        z = np.einsum("k,j,kjm->m", y, y, R)[:K + 1]
        y = (1 - r) * y + r * z
        xn = M @ y
        xn /= xn.sum()
        if np.abs(xn - x).max() < 1e-15:
            x = xn
            break
        x = xn
    return float((x * w).sum())


def simulate(N, u, r, reps, seed, sa=SA, sb=SB, mult=False):
    out = subprocess.run([BIN, str(N), str(L), str(u), str(sa), str(sb), str(-1 if mult else WFAR), str(r),
                          str(reps), str(seed)], capture_output=True, text=True, check=True)
    return [line.split("\t")[0] for line in out.stdout.split("\n") if line]


def main():
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    if not os.path.exists(BIN) or os.path.getmtime(BIN) < os.path.getmtime(BIN + ".c"):
        subprocess.run(["cc", "-O2", "-o", BIN, BIN + ".c", "-lm"], check=True)

    for u in (0.01, 0.1, 0.5):
        a, b = growth_rate(u, SA), growth_rate_recomb(u, SA, 0.0)
        assert abs(a - b) < 1e-6, (u, a, b)   # class truncation at K = 8
    conds = [(N, u, r, SA, SB, False) for r in (0.0, 0.5) for u in (0.01, 0.1, 0.5)
             for N in (100, 300, 1000)]
    conds += [(1000, 0.5, 0.0, SB, SB, False), (1000, 0.5, 0.5, SB, SB, False)]  # symmetric controls
    conds += [(N, u, r, SA, SB, True) for u in (0.01, 0.1) for N in (300, 1000) for r in (0.0, 0.5)]
    chunk = 50
    tasks = [(c, i) for c in conds for i in range(reps // chunk)]
    with ThreadPoolExecutor(jobs) as ex:
        res = list(ex.map(lambda t: simulate(t[0][0], t[0][1], t[0][2], chunk,
                                             1000 * conds.index(t[0]) + t[1] + 1, *t[0][3:]),
                          tasks))
    wins = {c: [] for c in conds}
    for (c, _), r in zip(tasks, res):
        wins[c] += r

    print(f"L = {L}, sA = {SA}, sB = {SB}, wfar = {WFAR}; {reps} replicates per row\n")
    print(f"{'N':>5} {'u':>5} {'r':>4} {'sA':>5} {'sB':>5} {'N*u':>6} {'sigma':>9} {'sigma~':>9} "
          f"{'pred P(A)':>9} {'sim P(A)':>9} {'95% CI':>15} {'unres':>5}")
    for c in conds:
        N, u, r, sa, sb, mult = c
        if mult and not conds[conds.index(c) - 1][5]:
            print("\nmultiplicative fitness (no epistasis)")
        if r == 0:
            sig = np.log(growth_rate(u, sa, mult) / growth_rate(u, sb, mult))
        else:
            sig = np.log(growth_rate_recomb(u, sa, r, mult=mult) / growth_rate_recomb(u, sb, r, mult=mult))
        approx = u * u / L * ((1 - sa) / sa - (1 - sb) / sb) if not mult else float("nan")
        pred = 1 / (1 + np.exp(-N * sig))
        w = wins[c]
        n = sum(x != "-" for x in w)
        p = sum(x == "A" for x in w) / n
        h = 1.96 * np.sqrt(p * (1 - p) / n)
        print(f"{N:>5} {u:>5} {r:>4} {sa:>5} {sb:>5} {N * u:>6g} {sig:>9.2e} {approx:>9.2e} "
              f"{pred:>9.3f} {p:>9.3f} {f'[{p - h:.3f},{p + h:.3f}]':>15} "
              f"{len(w) - n:>5}")


if __name__ == "__main__":
    main()
