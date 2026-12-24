#!/usr/bin/env python3
"""Fragility of four equally functional GFP backgrounds.

Data: Gonzalez Somermeyer et al. 2022 eLife (amacGFP, cgreGFP, ppluGFP2) and
Sarkisyan et al. 2016 (avGFP), as redistributed in the authors' repository
(see fetch_data.sh).  Fluorescence is log10; effects are relative to each wild type.

Tests
 T1 (theory Theorem 4 / idea 2): do equally functional backgrounds differ in the
    fraction of harmful single mutations (nu) and/or in how mild they are?  How
    large would U have to be for the mildness term U^2 dc / L to match U dnu?
 T2 (idea 1): is each wild type more robust than its neutral one-step neighbours?
    Paired by second mutation x: is x harmful more often in a neutral neighbour m
    than in the wild type?
 T3 (P-D2, second clause): how often do two individually neutral mutations make
    a harmful double mutant?
 T4: functional fraction at k mutations against the independent-sites
    expectation (sign of global epistasis per background).

Usage: python3 -I experiments/realdata/analyze_gfp.py [results/realdata/gfp]
"""
import sys, os
import numpy as np
import pandas as pd
from scipy import stats

D = sys.argv[1] if len(sys.argv) > 1 else 'results/realdata/gfp'
RNG = np.random.default_rng(20261219)
NEUTRAL = -0.1      # log10 effect >= this: neutral (wild-type replicate SD 0.03-0.08)
HARM = -0.3         # log10 effect < this: harmful (two-fold, the authors' cut-off)
NBOOT = 2000
NDRAW = 50         # noise-null draws per row
L_NT = 3 * 3 * 238  # single-nucleotide mutations of a ~238-codon gene (order of magnitude)
out = []


def p(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    out.append(s)


def load():
    """The authors' final amino-acid tables (data/final_datasets in their repository)."""
    d = pd.read_csv(os.path.join(D, 'amacGFP_cgreGFP_ppluGFP2__final_aminoacid_genotypes_to_brightness.csv'))
    d = pd.DataFrame({'gene': d.gene, 'geno': d.aa_genotype_native.astype(str),
                      'logF': np.log10(d.replicates_mean_brightness.clip(lower=1.0)),
                      'cells': d.total_cell_count})
    a = pd.read_csv(os.path.join(D, 'avGFP__rf_aminoacid_genotypes_to_brightness.csv'))
    a = pd.DataFrame({'gene': 'avGFP', 'geno': a.aa_genotype_native.astype(str),
                      'logF': a.log_brightness, 'cells': np.nan})
    x = pd.concat([d, a], ignore_index=True)
    x['muts'] = x.geno.map(lambda s: () if s == 'wt' else tuple(sorted(s.split(':'))))
    x['k'] = x.muts.map(len)
    return x


def barcode_noise():
    """Per-barcode false-harmful rate of wild-type (incl. synonymous) barcodes:
    P(log10 F < median - 0.3), at all cell counts and at >= the doubles' median."""
    b = pd.read_csv(os.path.join(D, 'avGFP_amacGFP_cgreGFP_ppluGFP2__wt_and_synonymous_barcodes.csv'),
                    index_col=0)
    return b


def dip_threshold(v):
    """Lowest point of the smoothed log10-fluorescence density between the dark
    (non-functional) mode and the bright (functional) mode."""
    v = np.asarray(v)
    grid = np.linspace(v.min(), v.max(), 2000)
    dens = stats.gaussian_kde(v, bw_method=0.05)(grid)
    peak = (dens[1:-1] > dens[:-2]) & (dens[1:-1] >= dens[2:]) & (dens[1:-1] > 0.05 * dens.max())
    modes = grid[1:-1][peak]
    lo, hi = modes.min(), modes.max()               # dark and bright modes
    between = (grid > lo) & (grid < hi)
    return grid[between][np.argmin(dens[between])], (lo, hi)


def boot(fn, *arrs):
    n = len(arrs[0])
    vals = []
    for _ in range(NBOOT):
        i = RNG.integers(0, n, n)
        vals.append(fn(*[a[i] for a in arrs]))
    return np.percentile(vals, [2.5, 97.5])


def cterm(delta):
    """Per-mutation contribution to c of Theorem 4 (single-genotype place):
    mildness part (1-s)/s for harmful mutations, 0 for the rest; s = 1 - 10^delta.
    The +1/2 of the theorem counts harmful mutations again, so it is left out here."""
    s = 1 - 10.0 ** np.minimum(delta, HARM)
    return np.where(delta < HARM, (1 - s) / s, 0.0)


x = load()
genes = ['avGFP', 'amacGFP', 'cgreGFP', 'ppluGFP']
summ = {}
p('# GFP backgrounds: single-mutant DFE, neighbour robustness, pairwise neutrality')
p(f'# neutral: log10 effect >= {NEUTRAL}; harmful: < {HARM}; bootstrap {NBOOT}')
p()
p('## T1. Single-mutant DFE per background')
p('gene     wt_logF thr   dark,bright modes   n_single  nu(>=-0.1)          nu(>=-0.3)          nonfunctional       '
  'mean s | harmful&functional   c\' (per mutation)')
for g in genes:
    y = x[x.gene == g]
    wt = y[y.k == 0].logF.iloc[0]
    thr, modes = dip_threshold(y.logF)
    sg = y[y.k == 1]
    dl = (sg.logF - wt).to_numpy()
    nf = (sg.logF < thr).to_numpy()
    nu1 = (dl >= NEUTRAL).mean(); nu3 = (dl >= HARM).mean(); nfr = nf.mean()
    hf = (dl < HARM) & ~nf
    s_hf = 1 - 10.0 ** dl[hf]
    cp = cterm(dl).mean()
    ci1 = boot(lambda a: (a >= NEUTRAL).mean(), dl)
    ci3 = boot(lambda a: (a >= HARM).mean(), dl)
    cinf = boot(lambda a: a.mean(), nf)
    summ[g] = dict(wt=wt, thr=thr, dl=dl, nf=nf, nu3=nu3, cp=cp, s_hf=s_hf, singles=sg, y=y)
    p(f'{g:8s} {wt:5.2f} {thr:5.2f} {modes[0]:.2f},{modes[1]:.2f}  {len(sg):6d}   {nu1:.3f} [{ci1[0]:.3f},{ci1[1]:.3f}]   '
      f'{nu3:.3f} [{ci3[0]:.3f},{ci3[1]:.3f}]   {nfr:.3f} [{cinf[0]:.3f},{cinf[1]:.3f}]   '
      f'{s_hf.mean() if len(s_hf) else float("nan"):.3f} (n={hf.sum()})          {cp:.4f}')
p()
p('Pairwise: difference in harmful fraction (Fisher exact); mildness of harmful-but-functional')
p('mutations (Mann-Whitney on s); dm = difference in mean (1-s)/s over ALL harmful mutations.')
p('Theorem 4: sigma = U*dnu + U^2*dc/L with dc = mean-over-mutations of (1-s)/s 1{harmful}.')
p(f'ratio = (U^2 |dc|/L) / (U |dnu|) at U = 1; it scales with U (L = {L_NT}).')
p('pair               dnu      Fisher p     ds(func)  MW p       dm       ratio@U=1')
for i, a in enumerate(genes):
    for b in genes[i + 1:]:
        A, B = summ[a], summ[b]
        ha, hb = (A['dl'] < HARM).sum(), (B['dl'] < HARM).sum()
        fp = stats.fisher_exact([[ha, len(A['dl']) - ha], [hb, len(B['dl']) - hb]])[1]
        mw = stats.mannwhitneyu(A['s_hf'], B['s_hf']).pvalue
        dnu = A['nu3'] - B['nu3']; dc = A['cp'] - B['cp']
        ma = cterm(A['dl'])[A['dl'] < HARM].mean(); mb = cterm(B['dl'])[B['dl'] < HARM].mean()
        p(f'{a:8s}-{b:8s}  {dnu:+.3f}   {fp:.2e}   {A["s_hf"].mean() - B["s_hf"].mean():+.3f}    '
          f'{mw:.2e}   {ma - mb:+.3f}   {abs(dc) / L_NT / abs(dnu):.1e}')
p()

p('## T4. Functional fraction at k mutations against independent sites (f1^k)')
p('gene     ' + ' '.join(f'k={k:<12d}' for k in range(1, 9)))
for g in genes:
    S = summ[g]; y = S['y']
    f1 = 1 - S['nf'].mean()
    row = []
    for k in range(1, 9):
        yk = y[y.k == k]
        obs = (yk.logF >= S['thr']).mean()
        row.append(f'{obs:.2f}/{f1 ** k:.2f}(n{len(yk)})')
    p(f'{g:8s} ' + ' '.join(f'{r:14s}' for r in row))
p('(observed/expected; observed < expected means harmful mutations combine synergistically)')
p()

bn = barcode_noise()


def residual_sampler(g):
    """Measurement-noise residuals of single wild-type barcodes (log10 F - median), drawn
    from barcodes whose cell count is within a factor 2 of the genotype's (avGFP: all)."""
    bb = bn[bn.gene == g].dropna(subset=['log_brightness'])
    res = (bb.log_brightness - bb.log_brightness.median()).to_numpy()
    cc = bb.clone_cell_count.to_numpy()
    order = np.argsort(cc); cc, res = cc[order], res[order]

    def draw(cells, k=NDRAW):
        if np.isnan(cc).all() or np.isnan(cells):
            return res[RNG.integers(0, len(res), k)]
        lo, hi = np.searchsorted(cc, cells / 2), np.searchsorted(cc, cells * 2)
        if hi - lo < 20:
            lo, hi = max(0, lo - 10), min(len(cc), hi + 10)
        return res[RNG.integers(lo, hi, k)]
    return draw


p('## T2. Wild type against its neutral one-step neighbours')
p('Each double m+x enters once (if both orientations qualify, one is chosen at random).')
p('harmful in wt: effect(x) < -0.3; harmful in m: logF(m+x) - ref(m) < -0.3, diff = P(h|m) - P(h|wt).')
p('ref(m), two versions:')
p('  single : the single-mutant measurement of m (m chosen as neutral from it: regression to the mean)')
p('  LOO    : wt + median over other wt-neutral partners x\' of logF(m+x\') - logF(x\'), leaving out')
p('           the x being tested (>= 3 partners); m chosen and stratified by this estimate.  PRIMARY.')
p(f'noise = expected diff from measurement noise alone (effect(x) plus a wild-type-barcode residual')
p(f'matched on cell count, {NDRAW} draws per row); excess = diff - noise; CI: two-way bootstrap over m, x.')
p('Only the m >= 0 stratum holds neighbours as fit as the wild type (what idea 1 asks about).')
p('gene     ref     m stratum        pairs   m    P(h|wt)  P(h|m)  diff     noise    excess [95% CI]')


def t2_table(g, r, ref):
    for lab, sel in (('all neutral', r.em >= NEUTRAL), ('[-0.10,-0.05)', (r.em >= NEUTRAL) & (r.em < -0.05)),
                     ('[-0.05, 0)', (r.em >= -0.05) & (r.em < 0)), ('>= 0 (equal fit)', r.em >= 0)):
        q = r[sel]
        if len(q) < 50:
            continue
        diff = q.hm.mean() - q.hw.mean(); noise = q.hn.mean() - q.hw.mean()
        ms, xs = q.m.unique(), q.x.unique()
        val = (q.hm.astype(float) - q.hn).to_numpy()
        bs = []
        for _ in range(500):
            wm = pd.Series(RNG.multinomial(len(ms), np.ones(len(ms)) / len(ms)), index=ms)
            wx = pd.Series(RNG.multinomial(len(xs), np.ones(len(xs)) / len(xs)), index=xs)
            w = (wm.reindex(q.m).to_numpy() * wx.reindex(q.x).to_numpy()).astype(float)
            if w.sum() > 0:
                bs.append((val * w).sum() / w.sum())
        lo, hi = np.percentile(bs, [2.5, 97.5])
        p(f'{g:8s} {ref:7s} {lab:16s} {len(q):6d} {len(ms):4d}  {q.hw.mean():.3f}    {q.hm.mean():.3f}   '
          f'{diff:+.4f}  {noise:+.4f}  {diff - noise:+.4f} [{lo:+.4f},{hi:+.4f}]')


for g in genes:
    S = summ[g]; y = S['y']; wt = S['wt']; sg = S['singles']
    single = dict(zip(sg.muts.map(lambda t: t[0]), sg.logF))
    draw = residual_sampler(g)
    d2 = y[y.k == 2]
    dbl = list(zip(d2.muts, d2.logF, d2.cells))
    # partners for the leave-one-out estimate of each m's effect
    part = {}
    for mu, lf, _ in dbl:
        for m, xx in ((mu[0], mu[1]), (mu[1], mu[0])):
            if xx in single and single[xx] - wt >= NEUTRAL:
                part.setdefault(m, []).append((xx, lf - single[xx]))
    for ref in ('single', 'LOO'):
        rows = []
        for mu, lf, cells in dbl:
            opts = []
            for m, xx in ((mu[0], mu[1]), (mu[1], mu[0])):
                if xx not in single:
                    continue
                if ref == 'single':
                    if m in single and single[m] - wt >= NEUTRAL and single[m] >= S['thr']:
                        opts.append((m, xx, single[m] - wt))
                else:
                    others = [v for x2, v in part.get(m, []) if x2 != xx]
                    if len(others) >= 3:
                        em = float(np.median(others))
                        if em >= NEUTRAL:
                            opts.append((m, xx, em))
            if not opts:
                continue
            m, xx, em = opts[RNG.integers(0, len(opts))]
            ex = single[xx] - wt
            rows.append((m, xx, em, ex < HARM, lf - (wt + em) < HARM, (ex + draw(cells) < HARM).mean()))
        t2_table(g, pd.DataFrame(rows, columns=['m', 'x', 'em', 'hw', 'hm', 'hn']), ref)
p('Positive excess: mutations are harmful more often one neutral step away than in the wild type,')
p('beyond what measurement noise produces.')
p()

p('## T3. Doubles made of two individually neutral mutations')
p('noise = harmful rate expected from measurement noise alone (additive effects plus a matched')
p(f'wild-type-barcode residual, {NDRAW} draws per row); excess = observed - noise.')
p('gene     n_pairs  harmful [95% CI]           noise    excess   nonfunctional')
for g in genes:
    S = summ[g]; y = S['y']; wt = S['wt']; sg = S['singles']
    single = dict(zip(sg.muts.map(lambda t: t[0]), sg.logF))
    draw = residual_sampler(g)
    rows = []
    d2 = y[y.k == 2]
    for mu, lf, cells in zip(d2.muts, d2.logF, d2.cells):
        if all(m in single and single[m] - wt >= NEUTRAL for m in mu):
            add = sum(single[m] - wt for m in mu)
            rows.append((lf - wt < HARM, lf < S['thr'], (add + draw(cells) < HARM).mean()))
    r = np.array(rows)
    ci = boot(lambda a: a.mean(), r[:, 0])
    p(f'{g:8s} {len(r):6d}   {r[:, 0].mean():.4f} [{ci[0]:.4f},{ci[1]:.4f}]   {r[:, 2].mean():.4f}   '
      f'{r[:, 0].mean() - r[:, 2].mean():+.4f}  {r[:, 1].mean():.4f}')

os.makedirs(D, exist_ok=True)
open(os.path.join(D, 'analysis_gfp.txt'), 'w').write('\n'.join(out) + '\n')
