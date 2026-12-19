#!/usr/bin/env python3
"""Autocovariance of neighbourhood statistics along evonet's neutral walk
(output of `nwtool walk`).  For each file prints the mean and sd of nu
(neutral fraction), the integrated autocorrelation time tau (in proposals,
tau = sum_{t>=0} rho(t), with rho(0) = 1, estimated by Sokal's windowing), and
the first-order prediction of Corollary 3.4:

    E_x[nu] - mean nu  ~=  sum_{t>=0} C_nu(t)  =  Var(nu) * tau .

Usage: python analyze_walk.py THIN file1.tsv [file2.tsv ...]
"""
import sys
import numpy as np


def iact(x, c=6.0):
    x = x - x.mean()
    n = len(x)
    f = np.fft.rfft(x, 2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:n] / np.arange(n, 0, -1)
    acf /= acf[0]
    tau = 1.0
    for m in range(1, n):
        tau = 1.0 + 2.0 * acf[1:m + 1].sum()
        if m >= c * tau:
            break
    return tau, acf


thin = int(sys.argv[1])
print("file\tmean_nu\tsd_nu\ttau_nu(proposals)\tVar*tau_sum\tmean_q\tsd_q\tmean_del1\tP(del2>0)")
for fn in sys.argv[2:]:
    a = np.genfromtxt(fn, names=True, delimiter="\t")
    nu = a["nu"]
    tau_s, acf = iact(nu)         # symmetric IACT in samples: 1 + 2 sum_{k>=1} rho
    # one-sided sum_{t>=0} rho(t) in proposals: (tau_s * thin + 1) / 2 (continuum approx)
    tau_p = (tau_s * thin + 1) / 2
    v = nu.var()
    print(f"{fn}\t{nu.mean():.4f}\t{nu.std():.4f}\t{tau_p:.0f}\t{v * tau_p:.4f}\t"
          f"{a['q'].mean():.4f}\t{a['q'].std():.4f}\t{a['del1'].mean():.4f}\t{(a['del2'] > 0).mean():.3f}")
