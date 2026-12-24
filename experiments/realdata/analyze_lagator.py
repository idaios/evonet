#!/usr/bin/env python3
"""P-D2 on a real cis-regulatory element: lambda PR promoter, 141 random double
mutants with both single mutants (Lagator et al. 2017 eLife 6:e25192, Figure 3
source data 1; fluorescence relative to wild type, six biological replicates).

P-D2 (theory/math/network_dynamics.md): pairs of deleterious regulatory mutations
show antagonistic or zero epistasis in log expression-fitness; pairs of
individually neutral mutations are rarely deleterious (<1%).

Function in each environment:
  no CI  : the promoter should be ON; lower expression is deleterious.
  with CI: the promoter should be OFF (repressed); higher expression is deleterious.
Log epistasis e = log10 f12 - log10 f1 - log10 f2 (f relative to wild type).
For a deleterious pair, 'antagonistic' means the double is less extreme than the
product of the singles: e > 0 without CI, e < 0 with CI.

Usage: PYTHONPATH=<openpyxl> python3 experiments/realdata/analyze_lagator.py [xlsx]
"""
import sys, os
import numpy as np
import pandas as pd
from scipy import stats

F = sys.argv[1] if len(sys.argv) > 1 else 'results/realdata/promoter/lagator_fig3-data1.xlsx'
v = pd.read_excel(F, header=None)
cols = ['id', 'f12', 'sd12', 'f1', 'sd1', 'f2', 'sd2']
noCI = v.iloc[152:293, 2:9].copy(); noCI.columns = cols
CI = v.iloc[152:293, 11:18].copy(); CI.columns = cols
eps = v.iloc[3:144, [1, 2, 5, 6, 9]].copy(); eps.columns = ['id', 'eps_noCI', 'q_noCI', 'eps_CI', 'q_CI']
NREP = 6
out = []


def p(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)


def classify(f, sd, sign):
    """sign=-1: lower is deleterious; +1: higher is deleterious. Welch-type
    t-test against the wild type (1, same relative SD as the mutant is assumed
    unknown, so a one-sample t on the six replicates' mean/sd)."""
    t = (f - 1) / (sd / np.sqrt(NREP))
    pval = 2 * stats.t.sf(np.abs(t), NREP - 1)
    dele = (np.sign(f - 1) == sign) & (pval < 0.05) & (np.abs(np.log10(f)) > np.log10(1.2))
    neut = (pval >= 0.05) | (np.abs(np.log10(f)) <= np.log10(1.2))
    return np.where(dele, 'D', np.where(neut, 'N', 'B'))


def run(df, name, sign, q):
    df = df.astype(float).copy()
    df['q'] = np.asarray(q, float)
    df['c1'] = classify(df.f1, df.sd1, sign)
    df['c2'] = classify(df.f2, df.sd2, sign)
    df['c12'] = classify(df.f12, df.sd12, sign)
    df['e'] = np.log10(df.f12) - np.log10(df.f1) - np.log10(df.f2)
    # SE of e by the delta method (six replicates each)
    df['se'] = np.sqrt(sum((df[s] / df[f]) ** 2 for f, s in (('f12', 'sd12'), ('f1', 'sd1'), ('f2', 'sd2')))
                       / NREP) / np.log(10)
    df['sig'] = np.abs(df.e / df.se) > stats.t.ppf(0.975, NREP - 1)
    p(f'## {name}: deleterious = {"lower" if sign < 0 else "higher"} expression than wild type')
    p('single-mutant classes (D deleterious, N neutral, B beneficial): ',
      dict(pd.Series(np.r_[df.c1, df.c2]).value_counts()))
    pair = df.c1 + df.c2
    pair = pair.str.replace('ND', 'DN').str.replace('BD', 'DB').str.replace('BN', 'NB')
    df['pair'] = pair
    p('pair  n   mean e    antagonistic  synergistic  (of significant)  median |e|   | authors q<0.05: ant syn')
    for k in ['DD', 'DN', 'NN']:
        x = df[df.pair == k]
        if not len(x):
            continue
        ant = (np.sign(x.e) == -sign) & x.sig     # less extreme than multiplicative
        syn = (np.sign(x.e) == sign) & x.sig
        qa = x.q < 0.05
        p(f'{k}   {len(x):3d}  {x.e.mean():+.3f}   {ant.sum():3d}           {syn.sum():3d}          '
          f'({x.sig.sum()})              {x.e.abs().median():.3f}        | {((np.sign(x.e) == -sign) & qa).sum():3d} '
          f'{((np.sign(x.e) == sign) & qa).sum():3d}')
    dd = df[df.pair == 'DD']
    if len(dd):
        k = int(((np.sign(dd.e) == -sign) & dd.sig).sum()); n = int(dd.sig.sum())
        bt = stats.binomtest(k, n, 0.5) if n else None
        w = stats.wilcoxon(dd.e * -sign)
        p(f'DD pairs: {k}/{n} significant ones antagonistic (binomial vs 0.5 p={bt.pvalue:.2g}); '
          f'Wilcoxon on e*sign p={w.pvalue:.2g}; median e = {dd.e.median():+.3f}')
        # floor/ceiling: how close are DD doubles to the measurement limit?
        p(f'DD doubles: min f12 = {dd.f12.min():.3f}, median f12 = {dd.f12.median():.3f}; '
          f'expected (f1*f2) median = {(dd.f1 * dd.f2).median():.3f}')
    nn = df[df.pair == 'NN']
    if len(nn):
        k = int((nn.c12 == 'D').sum())
        ci = stats.binomtest(k, len(nn)).proportion_ci()
        p(f'NN pairs whose double is deleterious: {k}/{len(nn)} = {k / len(nn):.3f} '
          f'[95% CI {ci.low:.3f},{ci.high:.3f}]  (P-D2 says < 0.01)')
        exp_d = int((np.sign(np.log10(nn.f1 * nn.f2)) == sign) .__and__(
            np.abs(np.log10(nn.f1 * nn.f2)) > np.log10(1.2)).sum())
        p(f'  of the {len(nn)} pairs, {exp_d} are expected deleterious (>1.2-fold) from the product of the singles alone; '
          f'{int(((nn.c12 == "D") & nn.sig & (np.sign(nn.e) == sign)).sum())} are significantly worse than the product')
    p()
    return df


p('# lambda PR: epistasis between promoter mutations (Lagator et al. 2017 data)')
p('# classification: |log10 f| > log10(1.2) and t-test p < 0.05 against wild type (6 replicates)')
p()
a = run(noCI, 'Without CI (promoter ON)', -1, eps.q_noCI)
b = run(CI, 'With CI (promoter repressed)', +1, eps.q_CI)
# cross-check our e against the authors' multiplicative epistasis
e_auth = np.log10(eps.eps_noCI.astype(float).to_numpy())
p(f'check: correlation of our log epistasis with the authors\' (no CI) r = '
  f'{np.corrcoef(a.e.to_numpy(), e_auth)[0, 1]:.4f}, max |diff| {np.abs(a.e.to_numpy() - e_auth).max():.4f}')
e_auth2 = np.log10(eps.eps_CI.astype(float).to_numpy())
p(f'check (with CI): max |diff| {np.abs(b.e.to_numpy() - e_auth2).max():.4f}')
dd = a[a.pair == 'DD']
singles = pd.concat([dd[['f1', 'sd1']].rename(columns={'f1': 'f', 'sd1': 's'}),
                     dd[['f2', 'sd2']].rename(columns={'f2': 'f', 'sd2': 's'})])
p(f'dependence: the {len(dd)} no-CI DD doubles use {singles.f.round(6).nunique()} distinct single mutants '
  f'(max reuse {singles.f.round(6).value_counts().max()}); binomial p values assume independence.')
for df, name, sign in ((a, 'no CI', -1), (b, 'with CI', +1)):
    q = df[(df.pair == 'DD') & df.sig].sample(frac=1, random_state=1)
    used, keep = set(), []
    for r in q.itertuples():                 # greedy: each single mutant used at most once
        k1, k2 = round(r.f1, 6), round(r.f2, 6)
        if k1 not in used and k2 not in used:
            used |= {k1, k2}; keep.append(np.sign(r.e) == -sign)
    if keep:
        ka = int(sum(keep)); n = len(keep)
        p(f'{name}: independent subset of significant DD pairs (each single once): {ka} antagonistic, '
          f'{n - ka} synergistic (binomial p = {stats.binomtest(ka, n).pvalue:.2g})')
for df, name in ((a, 'no-CI'), (b, 'with-CI')):
    nn = df[df.pair == 'NN']
    p(f'{name} NN pairs (f1, f2, f12, e, significant):')
    for r in nn.itertuples():
        p(f'  {r.f1:.2f} {r.f2:.2f} {r.f12:.3f} {r.e:+.3f} {bool(r.sig)}  CV1 {r.sd1 / r.f1:.2f} CV2 {r.sd2 / r.f2:.2f}')
if False:
    pass
os.makedirs('results/realdata', exist_ok=True)
open('results/realdata/analysis_lagator.txt', 'w').write('\n'.join(out) + '\n')
