#!/usr/bin/env python3
"""P-D2 on Kemble et al. 2020 (Sci Adv 6:eabb2236, doi:10.1126/sciadv.abb2236), Data S1.

Design: the -35 and -10 hexamers of two promoters, PLtetO-1 (araA) and PLlacO-1 (araB),
12 positions x 3 alternatives = 36 variants each, all 36 + 36 single-promoter mutants and all
36 x 36 = 1296 double mutants (one mutation in each promoter), fitness as log relative fitness
to the wild type per generation (Frel; median over barcodes, bootstrap 95% CI).
So every double is a pair of mutations regulating *different* genes (one shared phenotype, flux):
consistent with, but not a test of, the post-hoc hypothesis H-D2' (see FINDINGS.md).

Environments: Env1* (preliminary run, same inducers as Env1), Env1, Env2, Env3, EnvNoAra
(no arabinose: the pathway is not used; control). Most single mutants are beneficial in Env1 and
Env3 (expression too low or too high there); in Env2 AraA limits flux, so most mutations, which lower
expression, are harmful (the wild type is on the rising slope, not at an optimum).

Censoring: 133 cells hold the formula =-Inf (barcodes lost during the competition: fitness below
detection). They are read as -inf, not as missing. A double with median -inf and finite singles is
'censored'; if the lowest finite Frel in that environment (a detection limit) minus F_A + F_B is
negative, the double is certainly worse than additive ('censored, synergistic'). A finite median with
a -inf lower bound gets its SE from the upper half of the CI.

Direction: Data S2 gives each mutation's fitted ln activity relative to the wild type (median
estimate); 'down' < 0, 'up' > 0. Harmful pairs are split by direction.

Usage: python -I analyze_kemble.py <abb2236_Data_S1.xlsx> <abb2236_Data_S2.xlsx> <output.txt>
"""
import sys
import numpy as np
import pandas as pd
import openpyxl

ENVS = ['Env1*', 'Env1', 'Env2', 'Env3', 'EnvNoAra']
DELTAS = [0.01, 0.005, 0.02]       # |Frel| threshold for a non-neutral effect (per generation)
Z = 1.96
NMATCH = 2000
NBOOT = 2000
SEINF = 1.9                # SD of (eps_Env1 - eps_Env1*) / combined SE (includes a 1.3x scale difference between runs; conservative)
rng = np.random.default_rng(20261224)
out = []


def p(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    out.append(s)


def load(path):
    # data_only=False: the censored cells are the formula '=-Inf' (cached value '#NAME?')
    wb = openpyxl.load_workbook(path, read_only=True, data_only=False)
    rows = list(wb.worksheets[0].iter_rows(values_only=True))
    df = pd.DataFrame(rows[1:], columns=rows[0]).dropna(subset=['Genotype']).set_index('Genotype')
    isinf = df.map(lambda v: isinstance(v, str) and v.replace(' ', '').lower() == '=-inf')
    other = df.map(lambda v: isinstance(v, str)) & ~isinf
    df = df.mask(isinf, -np.inf).apply(pd.to_numeric, errors='coerce')
    return df, int(isinf.values.sum()), int(other.values.sum())


def load_direction(path):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    da, db = {}, {}
    for r in wb.worksheets[0].iter_rows(values_only=True):
        if isinstance(r[2], str) and r[2].startswith('PLtetO-1-araA '):
            da[r[2].split()[-1]] = 'down' if r[7] < 0 else 'up'
        elif isinstance(r[2], str) and r[2].startswith('PLlacO-1-araB '):
            db[r[2].split()[-1]] = 'down' if r[7] < 0 else 'up'
    return da, db


def env_table(df, e):
    m = df[f'{e} Frel median']
    lo = df[f'{e} Frel lower 95% bound']
    hi = df[f'{e} Frel upper 95% bound']
    se = ((hi - lo) / (2 * Z)).where(np.isfinite(lo), (hi - m) / Z)
    se = se.where(np.isfinite(m), np.nan)
    return m, lo, hi, se


def detection_limit(df, e):
    v = df[f'{e} Frel median'].values
    return np.min(v[np.isfinite(v)])


def classify(f, lo, hi, d):
    """'D' harmful, 'B' beneficial, 'N' neutral (|f| < d), None otherwise (small but significant)."""
    if np.isnan(f):
        return None
    if f == -np.inf or (f < -d and hi < 0):
        return 'D'
    if f > d and lo > 0:
        return 'B'
    if abs(f) < d:
        return 'N'
    return None


def pairs(df, e, d):
    m, lo, hi, se = env_table(df, e)
    A = sorted({g.split('.')[0] for g in df.index} - {'WT'})
    B = sorted({g.split('.')[1] for g in df.index} - {'WT'})
    ca = {a: classify(m[f'{a}.WT'], lo[f'{a}.WT'], hi[f'{a}.WT'], d) for a in A}
    cb = {b: classify(m[f'WT.{b}'], lo[f'WT.{b}'], hi[f'WT.{b}'], d) for b in B}
    L = detection_limit(df, e)
    rec = []
    for a in A:
        for b in B:
            g = f'{a}.{b}'
            fa, fb, fab = m[f'{a}.WT'], m[f'WT.{b}'], m[g]
            if np.isnan(fa) or np.isnan(fb) or np.isnan(fab):
                continue
            # status: 'ok' (all finite), 'cens_*' (double censored), 'single_inf' (a single is -inf)
            if not (np.isfinite(fa) and np.isfinite(fb)):
                st, eps, s = 'single_inf', np.nan, np.nan
            elif not np.isfinite(fab):
                # 'cens_syn_sig': even the double's upper bound is below F_A + F_B; 'cens_syn_pt': only the
                # point estimate (below the detection limit L) is below it; 'cens_amb': F_A + F_B < L already
                if np.isfinite(hi[g]) and hi[g] < fa + fb:
                    st = 'cens_syn_sig'
                elif L - fa - fb < 0:
                    st = 'cens_syn_pt'
                else:
                    st = 'cens_amb'
                eps, s = np.nan, np.nan
            else:
                st, eps = 'ok', fab - fa - fb
                s = np.sqrt(se[g] ** 2 + se[f'{a}.WT'] ** 2 + se[f'WT.{b}'] ** 2)
            rec.append(dict(a=a, b=b, ca=ca[a], cb=cb[b], fa=fa, fb=fb, fab=fab, eps=eps, se=s, st=st,
                            sig=bool(st == 'ok' and abs(eps) > Z * s), hi=hi[g], lo=lo[g], seab=se[g]))
    return pd.DataFrame(rec), ca, cb


def match_counts(dd):
    """Random maximal matchings: each araA and each araB allele used at most once."""
    sig = dd[dd.sig]
    ant, syn = [], []
    for _ in range(NMATCH):
        s = sig.sample(frac=1, random_state=int(rng.integers(1 << 31)))
        ua, ub, na, ns = set(), set(), 0, 0
        for r in s.itertuples():
            if r.a in ua or r.b in ub:
                continue
            ua.add(r.a); ub.add(r.b)
            if r.eps > 0:
                na += 1
            else:
                ns += 1
        ant.append(na); syn.append(ns)
    return np.array(ant), np.array(syn)


def boot_mean(dd):
    """Two-way bootstrap over araA and araB alleles of the mean eps of finite DD pairs
    (optimistic when one promoter has very few alleles)."""
    fin = dd[dd.st == 'ok']
    if len(fin) == 0:
        return np.nan, np.nan
    A, B = fin.a.unique(), fin.b.unique()
    res = []
    for _ in range(NBOOT):
        wa = pd.Series(rng.multinomial(len(A), np.ones(len(A)) / len(A)), index=A)
        wb = pd.Series(rng.multinomial(len(B), np.ones(len(B)) / len(B)), index=B)
        w = wa[fin.a].values * wb[fin.b].values
        if w.sum() == 0:
            continue
        res.append((w * fin.eps.values).sum() / w.sum())
    return np.quantile(res, [0.025, 0.975])


def allele_t(dd, col='b'):
    """Mean eps per allele of one promoter, then a one-sample t-test of those means against 0
    (alleles as the units; one-sided p for antagonism)."""
    from scipy import stats
    fin = dd[dd.st == 'ok']
    mu = fin.groupby(col).eps.mean()
    if len(mu) < 2:
        return mu, np.nan
    t = stats.ttest_1samp(mu.values, 0.0)
    return mu, (t.pvalue / 2 if t.statistic > 0 else 1 - t.pvalue / 2)


def binom_p(k, n):
    from math import comb
    if n == 0:
        return np.nan
    return min(1.0, 2 * sum(comb(n, i) for i in range(0, min(k, n - k) + 1)) / 2 ** n)


def main(path, path2, outpath):
    df, ninf, nother = load(path)
    da, db = load_direction(path2)
    p('# P-D2 on Kemble et al. 2020 Data S1 (two promoters, araA x araB; every double = mutations regulating different genes)')
    p(f'# {len(df)} genotypes; {ninf} cells =-Inf (censored: below detection), {nother} other non-numeric cells')
    for e in ENVS:
        c = [int(np.isneginf(df[f'{e} Frel {k}']).sum()) for k in ['median', 'lower 95% bound', 'upper 95% bound']]
        p(f'#   {e:9s} -inf medians {c[0]:3d}, lower bounds {c[1]:3d}, upper bounds {c[2]:3d}; detection limit (lowest finite median) {detection_limit(df, e):+.3f}')
    p(f'# direction (Data S2): araA down {sum(v == "down" for v in da.values())} / up {sum(v == "up" for v in da.values())}: '
      f'up = {sorted(k for k, v in da.items() if v == "up")}; araB down {sum(v == "down" for v in db.values())} / up '
      f'{sum(v == "up" for v in db.values())}: up = {sorted(k for k, v in db.items() if v == "up")}')
    p('# eps = F_AB - F_A - F_B (log fitness, multiplicative null); SE from 95% CI half-widths / 1.96, assumed independent')
    p('# harmful D: F < -delta and CI < 0; beneficial B: F > delta and CI > 0; neutral N: |F| < delta')
    p('')
    p('## Single mutants per environment (delta 0.01)')
    for e in ENVS:
        _, ca, cb = pairs(df, e, 0.01)
        allc = list(ca.values()) + list(cb.values())
        c = pd.Series([x for x in allc if x is not None]).value_counts()
        ninfs = sum(1 for g in [f'{a}.WT' for a in ca] + [f'WT.{b}' for b in cb] if df.loc[g, f'{e} Frel median'] == -np.inf)
        p(f'{e:9s} D {c.get("D", 0):2d} (of which -inf {ninfs})  N {c.get("N", 0):2d}  B {c.get("B", 0):2d}  unclassified {sum(x is None for x in allc)}'
          f'   (araA promoter D/N/B {sum(v=="D" for v in ca.values())}/{sum(v=="N" for v in ca.values())}/{sum(v=="B" for v in ca.values())};'
          f' araB promoter {sum(v=="D" for v in cb.values())}/{sum(v=="N" for v in cb.values())}/{sum(v=="B" for v in cb.values())})')

    p('')
    p('## Check against the authors: deleterious = CI < 0 (any size)')
    p('# paper: positive (antagonistic) epistasis in 100% (1/1), 97% and 98% of significant D x D pairs in Env1-3')
    for e in ['Env1', 'Env2', 'Env3']:
        t, _, _ = pairs(df, e, 0.0)
        dd = t[(t.ca == 'D') & (t.cb == 'D') & t.sig]
        p(f'{e:9s} significant DD {len(dd):4d}  antagonistic {int((dd.eps > 0).sum()):4d} ({(dd.eps > 0).mean() * 100 if len(dd) else np.nan:.0f}%)')

    for d in DELTAS:
        p('')
        p(f'## Pair tables, delta = {d}')
        p('# pairs within a type share alleles (full factorial): counts are not independent; see the per-allele blocks for tests')
        p('env       type  n     sig  antag synerg  | DD: mean eps [2-way allele bootstrap 95%]')
        for e in ENVS:
            t, _, _ = pairs(df, e, d)
            for ty, cond in [('DD', (t.ca == 'D') & (t.cb == 'D')), ('DN', ((t.ca == 'D') & (t.cb == 'N')) | ((t.ca == 'N') & (t.cb == 'D'))),
                             ('NN', (t.ca == 'N') & (t.cb == 'N'))]:
                s = t[cond]
                k = s[s.sig]
                na, ns = int((k.eps > 0).sum()), int((k.eps < 0).sum())
                if ty == 'DD' and len(k):
                    ci = boot_mean(s)
                    p(f'{e:9s} {ty}  {len(s):4d}  {len(k):4d}  {na:4d}  {ns:4d}   | {s[s.st == "ok"].eps.mean():+.4f} [{ci[0]:+.4f}, {ci[1]:+.4f}]')
                else:
                    p(f'{e:9s} {ty}  {len(s):4d}  {len(k):4d}  {na:4d}  {ns:4d}')

    p('')
    p('## DD pairs, delta 0.01: dependence (random maximal matchings, each allele used once) and the fitness floor')
    for e in ENVS:
        t, _, _ = pairs(df, e, 0.01)
        dd = t[(t.ca == 'D') & (t.cb == 'D')]
        if dd.sig.sum() == 0:
            p(f'{e:9s} no significant DD pairs')
            continue
        ant, syn = match_counts(dd)
        floor = detection_limit(df, e)
        below = dd[(dd.fa + dd.fb) < floor]
        k = dd[dd.sig & ((dd.fa + dd.fb) >= floor)]
        p(f'{e:9s} matched pairs: antag median {np.median(ant):.0f} (range {ant.min()}-{ant.max()}), synerg median {np.median(syn):.0f}'
          f' (range {syn.min()}-{syn.max()}); matchings with antag > synerg {np.mean(ant > syn) * 100:.0f}%;'
          f' sign test at the median: two-sided p {binom_p(int(np.median(syn)), int(np.median(ant) + np.median(syn))):.2g},'
          f' one-sided {binom_p(int(np.median(syn)), int(np.median(ant) + np.median(syn))) / 2:.2g} (n is capped by the smaller allele set)')
        mu, pt = allele_t(dd, 'b')
        p(f'{"":9s} per araB allele mean eps: {", ".join(f"{k} {v:+.3f}" for k, v in mu.items())}; t-test over araB alleles, one-sided p {pt:.2g}')
        p(f'{"":9s} detection limit (lowest finite Frel) {floor:+.3f}; DD pairs whose additive prediction lies below it {len(below)} of {len(dd)};'
          f' excluding them: significant {len(k)}, antag {int((k.eps > 0).sum())}, synerg {int((k.eps < 0).sum())}')
        p(f'{"":9s} median eps of significant DD {dd[dd.sig].eps.median():+.4f}; median F_A+F_B {(dd.fa + dd.fb).median():+.4f}; median F_AB {dd.fab.median():+.4f}')

    p('')
    p('## DD pairs, delta 0.01: per allele, masking, and CI inflation')
    p('# per allele: number of harmful alleles in each promoter and how many are antagonistic with every significant partner')
    p('# masking: F_AB >= min(F_A, F_B) (point estimate) and F_AB >= min(F_A, F_B) - 1.96 SE_AB (not significantly worse)')
    p(f'# inflated: significance with SE x {SEINF} (the Env1 / Env1* replicate shows run-to-run spread {SEINF}x the CI-based SE)')
    for e in ENVS:
        t, ca, cb = pairs(df, e, 0.01)
        dd = t[(t.ca == 'D') & (t.cb == 'D')]
        k = dd[dd.sig]
        if len(k) == 0:
            continue
        pa = k.groupby('a').eps.apply(lambda v: (v > 0).all())
        pb = k.groupby('b').eps.apply(lambda v: (v > 0).all())
        fin = dd[dd.st == 'ok']
        mask = (fin.fab >= np.minimum(fin.fa, fin.fb) - Z * fin.seab)
        mlit = (fin.fab >= np.minimum(fin.fa, fin.fb))
        infl = dd[np.abs(dd.eps) > Z * SEINF * dd.se]
        p(f'{e:9s} harmful alleles araA {sum(v == "D" for v in ca.values())}, araB {sum(v == "D" for v in cb.values())};'
          f' all-antagonistic alleles araA {int(pa.sum())}/{len(pa)}, araB {int(pb.sum())}/{len(pb)};'
          f' no worse than the worse single: point estimate {int(mlit.sum())}/{len(fin)}, not significantly worse {int(mask.sum())}/{len(fin)}; inflated-SE significant {len(infl)}: antag {int((infl.eps > 0).sum())}, synerg {int((infl.eps < 0).sum())}')

    p('')
    p('## DD pairs, delta 0.01, split by the direction of each mutation (Data S2), including censored doubles')
    p('# dir = araA x araB. n, finite, significant antag / synerg, censored: significantly synergistic / synergistic point estimate / ambiguous, pairs with a -inf single;'
      ' distinct araA / araB alleles; masked = F_AB >= min(F_A, F_B) - 1.96 SE_AB among finite')
    for e in ENVS:
        t, ca, cb = pairs(df, e, 0.01)
        dd = t[(t.ca == 'D') & (t.cb == 'D')].copy()
        if len(dd) == 0:
            continue
        dd['dir'] = [f'{da[a]} x {db[b]}' for a, b in zip(dd.a, dd.b)]
        for dname, s in dd.groupby('dir'):
            fin = s[s.st == 'ok']
            k = fin[fin.sig]
            mask = (fin.fab >= np.minimum(fin.fa, fin.fb) - Z * fin.seab)
            p(f'{e:9s} {dname:11s} n {len(s):3d}  finite {len(fin):3d}  sig antag {int((k.eps > 0).sum()):3d} / synerg {int((k.eps < 0).sum()):3d}'
              f'  censored syn sig {int((s.st == "cens_syn_sig").sum())} / point {int((s.st == "cens_syn_pt").sum())} / amb {int((s.st == "cens_amb").sum()):2d}  single -inf {int((s.st == "single_inf").sum()):2d}'
              f'  alleles {s.a.nunique()}/{s.b.unique().tolist() if s.b.nunique() <= 5 else s.b.nunique()}  masked {int(mask.sum())}/{len(fin)}')
    p('')
    p('## Censored doubles overall: classes of the two singles (delta 0.01)')
    for e in ENVS:
        t, _, _ = pairs(df, e, 0.01)
        c = t[t.st.str.startswith('cens')]
        if len(c) == 0:
            continue
        cl = (c.ca.fillna('-') + c.cb.fillna('-')).value_counts().to_dict()
        dirs = pd.Series([f'{da[a]}x{db[b]}' for a, b in zip(c.a, c.b)]).value_counts().to_dict()
        p(f'{e:9s} censored doubles {len(c)} (significantly synergistic {int((c.st == "cens_syn_sig").sum())}, synergistic point estimate {int((c.st == "cens_syn_pt").sum())}); single classes {cl}; directions {dirs}')

    p('')
    p('## DN pairs, delta 0.01: does a neutral mutation in one promoter change the effect of a harmful one in the other?')
    p('# aggravate: eps < 0 (the double is worse than the harmful single plus the neutral one); relieve: eps > 0')
    for e in ENVS:
        t, _, _ = pairs(df, e, 0.01)
        for side, cond in [('D in araA, N in araB', (t.ca == 'D') & (t.cb == 'N')), ('N in araA, D in araB', (t.ca == 'N') & (t.cb == 'D'))]:
            s = t[cond]
            if len(s) == 0:
                continue
            k = s[s.sig]
            ki = s[np.abs(s.eps) > Z * SEINF * s.se]
            p(f'{e:9s} {side}: {len(s):4d} pairs, significant {len(k):4d} (aggravate {int((k.eps < 0).sum())}, relieve {int((k.eps > 0).sum())});'
              f' inflated-SE {len(ki)} ({int((ki.eps < 0).sum())} / {int((ki.eps > 0).sum())}); median eps {s.eps.median():+.4f};'
              f' N alleles involved {s.b.nunique() if side.startswith("D") else s.a.nunique()}')

    p('')
    p('## Second clause of P-D2: is a double of two neutral mutations harmful? (|F| < delta for both singles)')
    p('env       delta  NN   harmful(F_AB<-delta, CI<0)  rate   expected if additive  harmful with |eps| > 1.96 SE')
    for d in DELTAS:
        for e in ENVS:
            t, _, _ = pairs(df, e, d)
            nn = t[(t.ca == 'N') & (t.cb == 'N')]
            if len(nn) == 0:
                p(f'{e:9s} {d:<5}  0')
                continue
            h = (nn.fab < -d) & (nn.hi < 0)
            exp_ = ((nn.fa + nn.fb) < -d).sum()
            p(f'{e:9s} {d:<5}  {len(nn):4d}  {int(h.sum()):4d}                        {h.mean():.3f}  {int(exp_):4d}                  {int((h & nn.sig).sum()):4d}')

    p('')
    p('## Replication: Env1 vs Env1* (same inducer concentrations, separate competition)')
    t1, _, _ = pairs(df, 'Env1', 0.01)
    t0, _, _ = pairs(df, 'Env1*', 0.01)
    j = t1.merge(t0, on=['a', 'b'], suffixes=('', '_r'))
    j = j[(j.st == 'ok') & (j.st_r == 'ok')]
    r = np.corrcoef(j.eps, j.eps_r)[0, 1]
    both = j[j.sig & j.sig_r]
    p(f'pairs {len(j)}; correlation of eps {r:.3f}; significant in both {len(both)}, same sign {int((np.sign(both.eps) == np.sign(both.eps_r)).sum())}')
    z = (j.eps - j.eps_r) / np.sqrt(j.se ** 2 + j.se_r ** 2)
    p(f'(eps - eps_rep) / combined SE: SD {z.std():.2f} (1 if the CIs are calibrated and the runs differ only by sampling)')
    b1 = np.polyfit(j.eps_r, j.eps, 1)
    zr = (j.eps - np.polyval(b1, j.eps_r)) / np.sqrt(j.se ** 2 + (b1[0] * j.se_r) ** 2)
    mad = 1.4826 * np.median(np.abs(zr - np.median(zr)))
    p(f'regression eps_Env1 on eps_Env1*: slope {b1[0]:.2f} (effects larger in Env1); residual z SD {zr.std():.2f}, robust {mad:.2f}'
      f' -> CIs about {mad:.1f}-{zr.std():.1f}x too narrow for noise; the {SEINF}x used above is a conservative sensitivity check')
    open(outpath, 'w').write('\n'.join(out) + '\n')


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], sys.argv[3])
