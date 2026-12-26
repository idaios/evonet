"""Proposition 9 with yeast double mutants: how do harmful mutations in different genes combine?

Data: Costanzo et al. 2016, Science 353:aaf1420 (doi:10.1126/science.aaf1420), Data File S1
(pair-wise format: query and array single-mutant fitness f_a, f_b, double-mutant fitness f_ab,
epsilon = f_ab - f_a f_b and its P value) and Data File S12 (protein complex standard).
Revised after an independent review (Dec 2026).

Design
* Primary set: NxN (deletion x deletion of non-essential genes): complete loss of both genes, the
  case Prop. 9 is about. ExN and ExE (temperature-sensitive alleles of essential genes, i.e. partial
  loss) are reported separately.
* Unit: the measurement. Repeated measurements of a gene pair are kept; CIs come from a bootstrap
  over genes (Poisson weights, a pair weighted by the product of its genes' weights). Sensitivity:
  gene pairs measured once only.
* Harmful: SMF < 0.8. Baseline strata: both >= 0.95 (neutral x neutral), one < 0.8 and the other
  >= 0.95, both < 0.8.
* Calls: P < 0.05 and |eps| > 0.08 (the paper's intermediate cut-off). Calls are compared between
  strata; they are not read as "fraction additive" (see the noise section).
* Scales: multiplicative (eps, = additivity of log fitness); additive in f (eps_add = f_ab - f_a -
  f_b + 1 = eps + (1 - f_a)(1 - f_b)), the right null if f is a Malthusian growth-rate ratio.
* Same complex: pairs sharing a complex of the standard, split by the complex's essential share
  (any shared complex with at least half of its genes essential = "essential complex"), CIs by resampling
  complexes.

Usage: python -I analyze_costanzo.py <S1 dir> <S12 xlsx> <output.txt>
"""
import os
import sys

import numpy as np
import pandas as pd

FILES = ['SGA_NxN.txt', 'SGA_ExN.txt', 'SGA_ExE.txt']
COLS = ['qs', 'qa', 'as', 'aa', 'type', 'eps', 'p', 'fq', 'fa', 'fab', 'sd']
CUT_E, CUT_P, HARM, NEUT = 0.08, 0.05, 0.8, 0.95
NBOOT = 300
RNG = np.random.default_rng(20261225)


def complexes(path):
    x = pd.read_excel(path)
    orf = [c for c in x.columns if 'ORF' in c][0]
    ess = [c for c in x.columns if 'Fraction of Essential' in c][0]
    gene2c, cess = {}, {}
    for i, (s, e) in enumerate(zip(x[orf].astype(str), x[ess])):
        cess[i] = float(e) >= 0.5  # column is a fraction (0-1) despite its "(%)" label
        for g in s.replace(';', ' ').split():
            gene2c.setdefault(g.strip(), set()).add(i)
    return gene2c, cess


def read(d, f):
    parts = []
    for ch in pd.read_csv(os.path.join(d, f), sep='\t', header=0, names=COLS, usecols=range(11),
                          chunksize=2_000_000, dtype={'qs': str, 'as': str, 'type': str}):
        ch = ch.dropna(subset=['eps', 'p', 'fq', 'fa', 'fab'])
        ch = ch.assign(gq=ch.qs.str.split('_').str[0], ga=ch['as'].str.split('_').str[0])
        parts.append(ch[['gq', 'ga', 'eps', 'p', 'fq', 'fa', 'fab']])
    k = pd.concat(parts, ignore_index=True)
    k = k[k.gq != k.ga].reset_index(drop=True)
    k['neg'] = (k.eps < -CUT_E) & (k.p < CUT_P)
    k['pos'] = (k.eps > CUT_E) & (k.p < CUT_P)
    k['eadd'] = k.eps + (1 - k.fq) * (1 - k.fa)
    k['addneg'] = k.eadd < -CUT_E
    k['addpos'] = k.eadd > CUT_E
    lo, hi = np.minimum(k.fq, k.fa), np.maximum(k.fq, k.fa)
    k['stratum'] = np.select([(lo >= NEUT), (lo < HARM) & (hi >= NEUT), (hi < HARM)],
                             ['neutral x neutral', 'harmful x neutral', 'harmful x harmful'], 'other')
    return k


def gene_boot(sub, cols, nboot=NBOOT):
    """Bootstrap over genes: returns array (nboot, len(cols)) of weighted means."""
    codes, uniq = pd.factorize(pd.concat([sub.gq, sub.ga]))
    a, b = codes[:len(sub)], codes[len(sub):]
    v = sub[cols].to_numpy(float)
    out = np.empty((nboot, len(cols)))
    for i in range(nboot):
        w = RNG.poisson(1.0, len(uniq)).astype(float)
        ww = w[a] * w[b]
        out[i] = ww @ v / ww.sum()
    return out


def ci(x):
    return np.percentile(x, [2.5, 97.5])


def stratum_table(k, p):
    p('stratum | measurements | median eps | SD eps | P(neg) [95% CI] | P(pos) [95% CI] | '
      'neg share of calls [95% CI] | median eps_add | P(eps_add < -0.08) | P(eps_add > +0.08)')
    res = {}
    for s in ['neutral x neutral', 'harmful x neutral', 'harmful x harmful']:
        sub = k[k.stratum == s]
        bs = gene_boot(sub, ['neg', 'pos'], nboot=100 if len(sub) > 2_000_000 else NBOOT)
        share = bs[:, 0] / (bs[:, 0] + bs[:, 1])
        res[s] = share
        cn, cp, cs = ci(bs[:, 0]), ci(bs[:, 1]), ci(share)
        p(f'{s} | {len(sub):,} | {sub.eps.median():+.4f} | {sub.eps.std():.3f} | '
          f'{sub.neg.mean():.4f} [{cn[0]:.4f}, {cn[1]:.4f}] | {sub.pos.mean():.4f} [{cp[0]:.4f}, {cp[1]:.4f}] | '
          f'{sub.neg.sum() / (sub.neg.sum() + sub.pos.sum()):.3f} [{cs[0]:.3f}, {cs[1]:.3f}] | '
          f'{sub.eadd.median():+.4f} | {sub.addneg.mean():.3f} | {sub.addpos.mean():.3f}')
    return res


def noise(k, p):
    """Replicate structure: gene pairs measured at least twice (orientations, alleles, temperatures)."""
    h = k[(k.stratum == 'harmful x harmful') & ~k.same]
    key = np.where(h.gq < h.ga, h.gq + '|' + h.ga, h.ga + '|' + h.gq)
    h = h.assign(key=key)
    g = h.groupby('key')
    first = g.nth(0).set_index('key')
    second = g.nth(1).set_index('key')
    j = first[['eps', 'neg', 'pos']].join(second[['eps', 'neg', 'pos']], rsuffix='2', how='inner')
    r = np.corrcoef(j.eps, j.eps2)[0, 1]
    sd_noise = np.std(j.eps - j.eps2) / np.sqrt(2)
    cov = np.cov(j.eps, j.eps2)[0, 1]
    p(f'Replicates (harmful x harmful, not same complex): {len(j):,} gene pairs measured >= 2 times.')
    p(f'  correlation of eps between two measurements {r:.2f}; noise SD {sd_noise:.3f}; '
      f'SD of true eps (from covariance) {np.sqrt(max(cov, 0)):.3f}')
    p(f'  P(neg again | neg) {j[j.neg].neg2.mean():.2f} (marginal {j.neg2.mean():.2f}); '
      f'P(pos again | pos) {j[j.pos].pos2.mean():.2f} (marginal {j.pos2.mean():.2f})')
    z = RNG.normal(0, sd_noise, 1_000_000)
    p(f'  a world with eps = 0 for every pair and this noise: P(|eps| > {CUT_E}) per sign '
      f'{(z < -CUT_E).mean():.3f} (calls also need P < 0.05, whose implied SEs are smaller than the '
      f'replicate noise, so they would pass most of these)')
    once = g.size()
    once = set(once[once == 1].index)
    o = h[h.key.isin(once)]
    p(f'  sensitivity, gene pairs measured once ({len(o):,}): P(neg) {o.neg.mean():.4f}, '
      f'P(pos) {o.pos.mean():.4f}, neg share {o.neg.sum() / (o.neg.sum() + o.pos.sum()):.3f}')


def same_complex(k, gene2c, cess, p):
    h = k[(k.stratum == 'harmful x harmful') & k.same].copy()
    sh = [gene2c.get(x, set()) & gene2c.get(y, set()) for x, y in zip(h.gq, h.ga)]
    h['ess'] = [any(cess[c] for c in s) for s in sh]
    h['cx'] = [min(s) for s in sh]
    p('Same complex, harmful x harmful: CIs by resampling complexes')
    p('subset | measurements | complexes | P(neg) [95% CI] | P(pos) [95% CI] | median eps | median eps_add')
    for name, sub in (('non-essential complexes', h[~h.ess]), ('essential complexes', h[h.ess])):
        if len(sub) < 10:
            p(f'{name} | {len(sub)} | too few')
            continue
        cx = sub.cx.unique()
        grp = {c: g for c, g in sub.groupby('cx')}
        bs = []
        for _ in range(NBOOT):
            pick = RNG.choice(cx, len(cx))
            b = pd.concat([grp[c] for c in pick])
            bs.append((b.neg.mean(), b.pos.mean()))
        bs = np.array(bs)
        cn, cp = ci(bs[:, 0]), ci(bs[:, 1])
        p(f'{name} | {len(sub):,} | {len(cx)} | {sub.neg.mean():.3f} [{cn[0]:.3f}, {cn[1]:.3f}] | '
          f'{sub.pos.mean():.3f} [{cp[0]:.3f}, {cp[1]:.3f}] | {sub.eps.median():+.4f} | {sub.eadd.median():+.4f}')


def main(d, s12, outp):
    gene2c, cess = complexes(s12)
    L = []
    p = L.append
    p('Costanzo et al. 2016 pair-wise SGA data. eps = f_ab - f_a f_b (multiplicative null);')
    p('eps_add = f_ab - f_a - f_b + 1 (additive null in f). Calls: P < 0.05 and |eps| > 0.08.')
    p(f'Strata by single-mutant fitness: harmful < {HARM}, neutral >= {NEUT}. Unit: measurement; '
      f'CIs: bootstrap over genes.\n')
    for f in FILES:
        k = read(d, f)
        k['same'] = [bool(gene2c.get(x, set()) & gene2c.get(y, set())) for x, y in zip(k.gq, k.ga)]
        tag = {'SGA_NxN.txt': 'NxN: deletion x deletion (primary)',
               'SGA_ExN.txt': 'ExN: essential TS allele x deletion',
               'SGA_ExE.txt': 'ExE: essential TS allele x essential TS allele'}[f]
        p(f'== {tag}; pairs not sharing a complex')
        stratum_table(k[~k.same], p)
        if f == 'SGA_NxN.txt':
            p('')
            noise(k, p)
        p('')
        same_complex(k, gene2c, cess, p)
        p('')
        del k
    open(outp, 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main(*sys.argv[1:4])
