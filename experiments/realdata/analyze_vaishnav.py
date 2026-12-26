"""Idea 1 / P9 with measured data: are native yeast promoter fragments more robust to single
mutations than random sequences of matched expression?

Data: Vaishnav et al. 2022, Nature 603:455 (doi:10.1038/s41586-022-04506-6), GEO GSE163045,
GSE163045_MolEvol_seq_data_SCUra_only.splitByOrigID.meanEL.min100Reads.txt.gz: one designed
test library, defined medium SC-Ura, one expression value (EL) per sequence, no replicates.
Revised after an independent review (Dec 2026).

Parent classes (each with measured single-base mutants; mutant ID = parent ID + _<pos><base>):
  native   : 80-bp native promoter fragments (YAL030W.6), random single mutants, ~17 each
  rand1    : random 80-mers (rand123) with one mutant each
  ED0      : unselected random 80-mers (*.randomSeq.N.ED0), ~18 mutants each: the start points of
             the model-designed sequences below
  robust / fragile : random 80-mers edited (ED > 0) by the authors' model to be robust or fragile,
             designed for SC-Ura or YPD (Glu): the positive control (the assay can see robustness)
Robustness of a parent: fraction of its mutants with |delta EL| < tau. Comparisons are matched on
the parent's EL (8 strata) with a cluster bootstrap over parents on both sides, and adjusted for
GC content in a regression (natives are AT-rich).

Usage: python -I analyze_vaishnav.py <GSE163045_MolEvol...txt.gz> <output.txt>
"""
import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import chi2

NBOOT = 2000
NBINS = 8
RNG = np.random.default_rng(20261225)
MUT = re.compile(r'^(.+)_(\d+)([ACGT])$')


def classify(b):
    if b.startswith('Y'):
        return 'native'
    if re.match(r'^rand\d+$', b):
        return 'rand1'
    m = re.match(r'^(Glu|SCUra)\.(robust|fragile)\.randomSeq\.(min\.)?\d+\.ED(\d+)$', b)
    if m:
        return 'ED0' if m.group(4) == '0' else f'{m.group(2)}_{m.group(1)}'
    return None


def load(path):
    g = pd.read_csv(path, sep='\t')
    el, sq = {}, {}
    for ids, s, e in zip(g.seqID, g.seq110, g.ExpressionLevel):
        for i in str(ids).split(';'):
            el[i], sq[i] = e, s
    rows = []
    for i in el:
        m = MUT.match(i)
        if not m or m.group(1) not in el:
            continue
        b = m.group(1)
        cls = classify(b)
        a, c = sq[b], sq[i]
        diff = [k for k in range(len(a)) if a[k] != c[k]]
        if cls is None or len(a) != len(c) or len(diff) != 1:
            continue
        core = a[17:97]  # variable 80 bp between the constant flanks
        rows.append(dict(cls=cls, base=b, pseq=a, pos=diff[0], frm=a[diff[0]], to=c[diff[0]],
                         elb=el[b], elm=el[i], gc=(core.count('G') + core.count('C')) / 80))
    r = pd.DataFrame(rows).dropna(subset=['elb', 'elm'])
    # the same unselected start sequence appears under several names: keep one copy per mutant
    r = r.drop_duplicates(['pseq', 'pos', 'to', 'cls']).reset_index(drop=True)
    r['delta'] = r.elm - r.elb
    r['ad'] = r.delta.abs()
    r['nr1'] = (r.ad >= 1).astype(float)
    r['nr05'] = (r.ad >= 0.5).astype(float)
    r['dec1'] = (r.delta <= -1).astype(float)
    r['at2gc'] = (r.frm.isin(['A', 'T']) & r.to.isin(['G', 'C'])).astype(float)
    return r


def strata_edges(r):
    return np.quantile(r.elb, np.linspace(0, 1, NBINS + 1))


def stratum(elb, q):
    return np.clip(np.searchsorted(q, elb, side='right') - 1, 0, NBINS - 1)


def matched(a, b, col, q):
    """mean of col in a, minus b reweighted to a's distribution over parent-EL strata."""
    sa, sb = stratum(a.elb.to_numpy(), q), stratum(b.elb.to_numpy(), q)
    va, vb = a[col].to_numpy(), b[col].to_numpy()
    wa = np.bincount(sa, minlength=NBINS) / len(sa)
    ma = np.bincount(sa, va, NBINS) / np.maximum(np.bincount(sa, minlength=NBINS), 1)
    nb = np.bincount(sb, minlength=NBINS)
    mb = np.bincount(sb, vb, NBINS) / np.maximum(nb, 1)
    ok = (wa > 0) & (nb > 0)
    w = wa[ok] / wa[ok].sum()
    return float(w @ ma[ok]), float(w @ mb[ok])


def cluster_resample(d):
    keys = d.base.unique()
    groups = d.groupby('base').indices
    pick = RNG.choice(keys, len(keys))
    return d.iloc[np.concatenate([groups[k] for k in pick])]


def compare(r, ca, cb, cols, q, p):
    a, b = r[r.cls.isin(ca)], r[r.cls.isin(cb)]
    res = {c: matched(a, b, c, q) for c in cols}
    bs = {c: [] for c in cols}
    for _ in range(NBOOT):
        ra, rb = cluster_resample(a), cluster_resample(b)
        for c in cols:
            x, y = matched(ra, rb, c, q)
            bs[c].append(x - y)
    parts = []
    for c in cols:
        lo, hi = np.percentile(bs[c], [2.5, 97.5])
        x, y = res[c]
        parts.append(f'{c} {x:.3f} vs {y:.3f}, diff {x - y:+.3f} [{lo:+.3f}, {hi:+.3f}]')
    p(f'{"+".join(ca)} ({a.base.nunique()} parents, {len(a)} mutants) vs {"+".join(cb)} '
      f'({b.base.nunique()}, {len(b)}): ' + '; '.join(parts))


def regression(r, p):
    d = r[r.cls.isin(['native', 'rand1', 'ED0'])].copy()
    z = (d.elb - d.elb.mean()) / d.elb.std()

    def design(dd, zz):
        return np.column_stack([np.ones(len(dd)), (dd.cls == 'native').astype(float), zz, zz ** 2, zz ** 3,
                                (dd.gc - 0.45) * 10])

    out = {}
    for col in ('nr1', 'dec1'):
        for with_gc in (False, True):
            X = design(d, z)
            if not with_gc:
                X = X[:, :5]
            beta = np.linalg.lstsq(X, d[col].to_numpy(), rcond=None)[0]
            bs = []
            groups = d.groupby('base').indices
            keys = np.array(list(groups))
            for _ in range(NBOOT // 4):
                idx = np.concatenate([groups[k] for k in RNG.choice(keys, len(keys))])
                Xb, yb = X[idx], d[col].to_numpy()[idx]
                bs.append(np.linalg.lstsq(Xb, yb, rcond=None)[0][1])
            lo, hi = np.percentile(bs, [2.5, 97.5])
            gc = f', GC slope per 0.1 {beta[5]:+.3f}' if with_gc else ''
            out[(col, with_gc)] = f'{beta[1]:+.3f} [{lo:+.3f}, {hi:+.3f}]{gc}'
    p('Linear probability model, natives vs rand1 + ED0; covariates: cubic in parent EL (+ parent GC);')
    p('cluster bootstrap over parents. Native effect on:')
    for col, name in (('nr1', 'P(|delta| >= 1)'), ('dec1', 'P(delta <= -1)')):
        p(f'  {name}: without GC {out[(col, False)]}; with GC {out[(col, True)]}')


def dispersion(d, tau, q, center):
    """chi2/df of per-parent non-robust counts against a binomial with EL-stratum rates."""
    d = d.copy()
    if center:
        med = d.groupby('base').delta.transform(lambda s: pd.Series(
            [np.median(np.delete(s.to_numpy(), i)) for i in range(len(s))], index=s.index))
        d['delta'] = d.delta - med
    d['y'] = (d.delta.abs() >= tau).astype(float)
    d['s'] = stratum(d.elb.to_numpy(), q)
    rate = d.groupby('s').y.mean()
    d['e'] = d.s.map(rate)
    g = d.groupby('base').agg(k=('y', 'sum'), e=('e', 'sum'), v=('e', lambda x: (x * (1 - x)).sum()))
    chi = float(((g.k - g.e) ** 2 / g.v.clip(lower=1e-9)).sum())
    return chi / (len(g) - 1), chi, len(g) - 1


def main(inp, outp):
    r = load(inp)
    q = strata_edges(r[r.cls.isin(['native', 'rand1', 'ED0'])])
    L = []
    p = L.append
    p('Vaishnav et al. 2022, SC-Ura test library. delta = EL(mutant) - EL(parent).')
    p('Non-robust mutant: |delta| >= tau. All comparisons matched on parent EL (8 strata).\n')
    p('class | parents | mutants | parent EL median | parent GC | P(|delta|>=1) | P(delta<=-1) | AT->GC share')
    for c in ['native', 'rand1', 'ED0', 'robust_SCUra', 'fragile_SCUra', 'robust_Glu', 'fragile_Glu']:
        g = r[r.cls == c]
        if len(g):
            p(f'{c} | {g.base.nunique()} | {len(g)} | {g.elb.median():.2f} | {g.gc.mean():.3f} | '
              f'{g.nr1.mean():.3f} | {g.dec1.mean():.3f} | {g.at2gc.mean():.2f}')
    p('\nPositive control (designed for SC-Ura, the measured medium) and the main comparisons:')
    cols = ['nr1', 'nr05', 'dec1']
    compare(r, ['robust_SCUra'], ['fragile_SCUra'], cols, q, p)
    compare(r, ['robust_SCUra'], ['ED0'], cols, q, p)
    compare(r, ['native'], ['rand1'], cols, q, p)
    compare(r, ['native'], ['ED0'], cols, q, p)
    compare(r, ['native'], ['rand1', 'ED0'], cols, q, p)
    p('')
    regression(r, p)
    p('\nHeterogeneity of robustness among parents (chi2/df against EL-stratum binomial rates;')
    p('ED0 parents subsampled to 18 mutants; centred = delta minus the leave-one-out median of the')
    p("parent's other mutants, which removes the parent's own measurement error):")
    nat = r[r.cls == 'native']
    ed0 = r[r.cls == 'ED0']
    ed0 = ed0.sample(frac=1, random_state=1).groupby('base').head(18)
    for tau in (1.0, 0.5):
        for center in (False, True):
            a = dispersion(nat, tau, q, center)
            b = dispersion(ed0, tau, q, center)
            p(f'  tau {tau}, {"centred" if center else "raw"}: native {a[0]:.2f} ({a[2]} df), '
              f'ED0 random {b[0]:.2f} ({b[2]} df)')
    open(outp, 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
