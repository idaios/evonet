"""Figure 6: tests against experimental data (manuscript section 2.6, H9-H13).

(A) GFP orthologues (Gonzalez Somermeyer et al. 2022; avGFP from Sarkisyan et al. 2016):
    neutrality nu = fraction of single mutants with log10 effect >= -0.3, per background,
    bootstrap 95% CI (analyze_gfp.py, section T1; same seed and call order, so the CIs equal
    results/realdata/gfp/analysis_gfp.txt).
(B) Epistasis of harmful pairs, sign on the log scale (eps = log w_ab - log w_a - log w_b, i.e. the
    multiplicative null): share of all harmful x harmful pairs called significantly synergistic
    (left) or antagonistic (right).
      lambda PR without CI (Lagator et al. 2017; analyze_lagator.py, log10 expression)
      araA x araB, Env2 and Env3 (Kemble et al. 2020; analyze_kemble.py, Frel = log fitness/gen.)
      yeast NxN deletions, pairs not sharing a complex (Costanzo et al. 2016; analyze_costanzo.py;
        eps = f_ab - f_a f_b, whose sign equals that of log f_ab - log f_a - log f_b), with the
        neutral x neutral baseline in gray; gene-bootstrap CIs as in the script
      model, del x del site pairs at p = 1 (theory/math/network_dynamics.md section 3.5; exact
        enumeration, no significance call)
    Significance calls differ between datasets (noted in the panel).
(C) Yeast promoter fragments (Vaishnav et al. 2022; analyze_vaishnav.py): fraction of single
    mutants with |delta EL| >= 1, per parent class, reweighted to one reference distribution of
    parent expression (the pooled native + random mutants over the script's 8 EL strata), with
    cluster-bootstrap (over parents) 95% CIs. The script's own contrasts (each matched to its
    first class) and the GC-adjusted native effect are printed in the panel, computed live by
    the script's functions in the script's call order (so they equal analysis_vaishnav.txt).

Colours: B: synergistic ORANGE, antagonistic BLUE (as in the model figures). C: native BLUE
(the class under test), random GRAY (the null), designed robust AQUA, designed fragile ORANGE
(positive controls); every class is also named on the x axis and has its own marker.

Usage: python -I paper2/figures/fig6.py [--recompute]   (run from anywhere)
Costanzo summary is cached in results/figcache/fig6 (reading S1 NxN takes a few minutes, ~3 GB RAM).
"""
import ast
import contextlib
import io
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import style  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
RD = os.path.join(ROOT, 'experiments', 'realdata')
DATA = os.path.join(ROOT, 'results', 'realdata')
SCRATCH = os.environ.get('FIG6_PYLIB_DIR', '/tmp/claude-1000/s/172599738201/scratchpad')  # only for openpyxl if missing
PYLIB = os.path.join(SCRATCH, 'pylib')      # openpyxl, if the env lacks it
CACHE = os.path.join(ROOT, 'results', 'figcache', 'fig6')
sys.path.insert(0, RD)
if os.path.isdir(PYLIB):
    sys.path.append(PYLIB)
RECOMPUTE = '--recompute' in sys.argv


def partial_module(path, argv, stop=None):
    """Execute the top-level statements of an analysis script that has no main() guard, up to
    (not including) the first statement whose source starts with `stop`; stdout is swallowed.
    Returns the namespace. Used for analyze_gfp.py and analyze_lagator.py."""
    src = open(path).read()
    tree = ast.parse(src)
    body = []
    for node in tree.body:
        if stop and ast.get_source_segment(src, node).startswith(stop):
            break
        body.append(node)
    ns = {'__name__': os.path.basename(path)[:-3], '__file__': path}
    old = sys.argv
    sys.argv = argv
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            exec(compile(ast.Module(body=body, type_ignores=[]), path, 'exec'), ns)
    finally:
        sys.argv = old
    return ns


def cached(name, fn):
    os.makedirs(CACHE, exist_ok=True)
    f = os.path.join(CACHE, name + '.json')
    if os.path.exists(f) and not RECOMPUTE:
        return json.load(open(f))
    res = fn()
    json.dump(res, open(f, 'w'), indent=1)
    return res


# ---------------------------------------------------------------- (A) GFP
def gfp():
    ns = partial_module(os.path.join(RD, 'analyze_gfp.py'), ['analyze_gfp.py', os.path.join(DATA, 'gfp')],
                        stop='x = load()')
    x = ns['load']()
    res = []
    for g in ['avGFP', 'amacGFP', 'cgreGFP', 'ppluGFP']:     # T1 loop, same boot() call order
        y = x[x.gene == g]
        wt = y[y.k == 0].logF.iloc[0]
        thr, _ = ns['dip_threshold'](y.logF)
        sg = y[y.k == 1]
        dl = (sg.logF - wt).to_numpy()
        nf = (sg.logF < thr).to_numpy()
        ns['boot'](lambda a: (a >= ns['NEUTRAL']).mean(), dl)
        ci3 = ns['boot'](lambda a: (a >= ns['HARM']).mean(), dl)
        ns['boot'](lambda a: a.mean(), nf)
        res.append(dict(gene=g, n=int(len(dl)), nu=float((dl >= ns['HARM']).mean()),
                        lo=float(ci3[0]), hi=float(ci3[1])))
    return res


# ---------------------------------------------------------------- (B) epistasis
def binom_ci(k, n):
    c = stats.binomtest(k, n).proportion_ci(method='exact')
    return [float(c.low), float(c.high)]


def lagator():
    ns = partial_module(os.path.join(RD, 'analyze_lagator.py'),
                        ['analyze_lagator.py', os.path.join(DATA, 'promoter', 'lagator_fig3-data1.xlsx')],
                        stop='e_auth =')
    a = ns['a']                                   # without CI: lower expression is harmful (sign -1)
    dd = a[a.pair == 'DD']
    n, syn, ant = len(dd), int(((dd.e < 0) & dd.sig).sum()), int(((dd.e > 0) & dd.sig).sum())
    return dict(n=n, syn=syn, ant=ant, syn_ci=binom_ci(syn, n), ant_ci=binom_ci(ant, n))


def kemble():
    import analyze_kemble as K
    df, _, _ = K.load(os.path.join(DATA, 'promoter', 'kemble_s1', 'abb2236_Data_S1.xlsx'))
    out = {}
    for e in ['Env2', 'Env3']:
        t, _, _ = K.pairs(df, e, 0.01)
        dd = t[(t.ca == 'D') & (t.cb == 'D')]
        n, syn, ant = len(dd), int((dd.sig & (dd.eps < 0)).sum()), int((dd.sig & (dd.eps > 0)).sum())
        out[e] = dict(n=n, syn=syn, ant=ant, syn_ci=binom_ci(syn, n), ant_ci=binom_ci(ant, n),
                      n_alleles=[int(dd.a.nunique()), int(dd.b.nunique())])
    return out


def costanzo():
    """Pairs not sharing a complex, NxN. Reproduces analyze_costanzo.stratum_table (same RNG order:
    neutral x neutral, harmful x neutral, harmful x harmful)."""
    import analyze_costanzo as C
    gene2c, _ = C.complexes(os.path.join(DATA, 'costanzo', 'S12_complex_standard.xlsx'))
    k = C.read(os.path.join(DATA, 'costanzo', 'S1'), 'SGA_NxN.txt')
    k['same'] = [bool(gene2c.get(x, set()) & gene2c.get(y, set())) for x, y in zip(k.gq, k.ga)]
    k = k[~k.same]
    out = {}
    for s in ['neutral x neutral', 'harmful x neutral', 'harmful x harmful']:
        sub = k[k.stratum == s]
        bs = C.gene_boot(sub, ['neg', 'pos'], nboot=100 if len(sub) > 2_000_000 else C.NBOOT)
        share = bs[:, 0] / (bs[:, 0] + bs[:, 1])
        out[s] = dict(n=int(len(sub)), neg=float(sub.neg.mean()), pos=float(sub.pos.mean()),
                      neg_ci=[float(v) for v in C.ci(bs[:, 0])], pos_ci=[float(v) for v in C.ci(bs[:, 1])],
                      negshare=float(sub.neg.sum() / (sub.neg.sum() + sub.pos.sum())),
                      negshare_ci=[float(v) for v in C.ci(share)], median_eps=float(sub.eps.median()))
    return out


def model():
    """syn / ant / additive shares among harmful x harmful site pairs at p = 1, from the exact
    enumeration made by fig2.py (1000 genotypes per set; results/figcache/fig2/C_epistasis_100.tsv).
    Run fig2.py first. The 40-genotype table in network_dynamics.md section 3.5 is too small."""
    import pandas as pd
    f = os.path.join(ROOT, 'results', 'figcache', 'fig2', 'C_epistasis_100.tsv')
    t = pd.read_csv(f, sep='\t', index_col=0)
    names = {'random': 'random $d=0$', 'N1000_mu0.5_free': 'evolved $\\mu$=.5 free'}
    return {names[k]: dict(syn=float(t.loc[k, 'syn']), ant=float(t.loc[k, 'ant']), zero=float(t.loc[k, 'add']))
            for k in names}


# ---------------------------------------------------------------- (C) Vaishnav
def vaishnav():
    import analyze_vaishnav as V
    r = V.load(os.path.join(DATA, 'vaishnav',
                            'GSE163045_MolEvol_seq_data_SCUra_only.splitByOrigID.meanEL.min100Reads.txt.gz'))
    q = V.strata_edges(r[r.cls.isin(['native', 'rand1', 'ED0'])])
    # the script's contrasts, in its call order (identical RNG stream -> identical CIs)
    L = []
    cols = ['nr1', 'nr05', 'dec1']
    for ca, cb in [(['robust_SCUra'], ['fragile_SCUra']), (['robust_SCUra'], ['ED0']), (['native'], ['rand1']),
                   (['native'], ['ED0']), (['native'], ['rand1', 'ED0'])]:
        V.compare(r, ca, cb, cols, q, L.append)
    V.regression(r, L.append)

    def num(s):
        return float(s.replace('−', '-'))

    def diff_of(line):          # 'nr1 a vs b, diff +x [lo, hi]'
        part = line.split(': ', 1)[1].split(';')[0]
        d = part.split('diff ')[1]
        return [num(d.split(' [')[0]), num(d.split('[')[1].split(',')[0]), num(d.split(', ')[1].rstrip(']'))]

    contrasts = dict(robust_fragile=diff_of(L[0]), native_random=diff_of(L[4]))
    gl = next(l for l in L if l.strip().startswith('P(|delta| >= 1)'))
    w = gl.split('with GC ')[1]
    contrasts['native_random_gc'] = [num(w.split(' [')[0]), num(w.split('[')[1].split(',')[0]),
                                     num(w.split(', ')[1].split(']')[0])]
    # class levels, reweighted to the pooled native + random EL distribution over the 8 strata
    ref = r[r.cls.isin(['native', 'rand1', 'ED0'])]
    wref = np.bincount(V.stratum(ref.elb.to_numpy(), q), minlength=V.NBINS) / len(ref)

    def level(d):
        s = V.stratum(d.elb.to_numpy(), q)
        nb = np.bincount(s, minlength=V.NBINS)
        m = np.bincount(s, d.nr1.to_numpy(), V.NBINS) / np.maximum(nb, 1)
        ok = nb > 0
        return float(wref[ok] @ m[ok] / wref[ok].sum())

    levels = {}
    for name, cl in [('robust', ['robust_SCUra']), ('fragile', ['fragile_SCUra']), ('native', ['native']),
                     ('random', ['rand1', 'ED0'])]:
        d = r[r.cls.isin(cl)]
        bs = [level(V.cluster_resample(d)) for _ in range(V.NBOOT)]
        levels[name] = dict(val=level(d), lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)),
                            parents=int(d.base.nunique()), mutants=int(len(d)), raw=float(d.nr1.mean()))
    return dict(levels=levels, contrasts=contrasts, script_lines=L)


# ---------------------------------------------------------------- figure
def main():
    A = cached('gfp', gfp)
    lam = cached('lagator', lagator)
    kem = cached('kemble', kemble)
    cos = cached('costanzo', costanzo)
    mod = model()
    vai = cached('vaishnav', vaishnav)
    for k, v in [('gfp', A), ('lagator', lam), ('kemble', kem), ('costanzo', cos), ('model', mod)]:
        print(k, json.dumps(v))
    print('vaishnav', json.dumps({k: v for k, v in vai.items() if k != 'script_lines'}))

    fig = plt.figure(figsize=(style.WIDTH_FULL, 80 * style.MM))
    gs = fig.add_gridspec(1, 3, width_ratios=[0.72, 1.5, 1.0], wspace=0.75,
                          left=0.075, right=0.995, top=0.88, bottom=0.30)
    axA, axB, axC = (fig.add_subplot(gs[0, i]) for i in range(3))

    # (A) -----------------------------------------------------------------
    names = {'ppluGFP': 'ppluGFP2'}
    xs = np.arange(len(A))
    for i, d in enumerate(A):
        axA.errorbar(i, d['nu'], yerr=[[d['nu'] - d['lo']], [d['hi'] - d['nu']]], fmt='o', color=style.BLUE,
                     ms=4, lw=1.0, capsize=0)
    axA.set_xticks(xs, [names.get(d['gene'], d['gene']) for d in A], rotation=35, ha='right',
                   rotation_mode='anchor')
    axA.set_xlim(-0.5, len(A) - 0.5)
    axA.set_ylim(0.7, 0.95)
    axA.set_ylabel('neutrality $\\nu$ (fraction of single\nmutants with $\\log_{10}$ effect $\\geq$ \u22120.3)')
    axA.grid(axis='x', visible=False)
    axA.set_title('GFP orthologues', loc='left', fontsize=7)
    style.panel_label(axA, 'A', x=-0.55)

    # (B) -----------------------------------------------------------------
    hh, nn = cos['harmful x harmful'], cos['neutral x neutral']
    mr, me = mod['random $d=0$'], mod['evolved $\\mu$=.5 free']
    rows = [  # label, syn, ant, syn_ci, ant_ci, colour mode, n text
        ('$\\lambda$ PR, one element\n(Lagator 2017)', lam['syn'] / lam['n'], lam['ant'] / lam['n'],
         lam['syn_ci'], lam['ant_ci'], 'c', f"n = {lam['n']}"),
        ('araA $\\times$ araB, Env2\n(Kemble 2020)', kem['Env2']['syn'] / kem['Env2']['n'],
         kem['Env2']['ant'] / kem['Env2']['n'], kem['Env2']['syn_ci'], kem['Env2']['ant_ci'], 'c',
         f"n = {kem['Env2']['n']}"),
        ('araA $\\times$ araB, Env3', kem['Env3']['syn'] / kem['Env3']['n'], kem['Env3']['ant'] / kem['Env3']['n'],
         kem['Env3']['syn_ci'], kem['Env3']['ant_ci'], 'c', f"n = {kem['Env3']['n']}"),
        ('yeast deletions, other\nmodules (Costanzo 2016)', hh['neg'], hh['pos'], hh['neg_ci'], hh['pos_ci'], 'c',
         f"n = {hh['n']:,}"),
        ('  baseline: neutral $\\times$ neutral', nn['neg'], nn['pos'], nn['neg_ci'], nn['pos_ci'], 'g',
         f"n = {nn['n'] / 1e6:.1f}M"),
        ('model, random optima', mr['syn'], mr['ant'], None, None, 'c', 'exact'),
        ('model, evolved optima\n($\\mu$ 0.5, recombining)', me['syn'], me['ant'], None, None, 'c', 'exact'),
    ]
    ys = np.arange(len(rows))[::-1].astype(float)
    ys[-2:] -= 0.35                      # gap between data and model
    hgt = 0.62
    for y, (lab, s, a, sci, aci, mode, ntxt) in zip(ys, rows):
        cs = style.GRAY if mode == 'g' else style.ORANGE
        ca = style.GRAY_LIGHT if mode == 'g' else style.BLUE
        axB.barh(y, -s, height=hgt, color=cs, lw=0)
        axB.barh(y, a, height=hgt, color=ca, lw=0)
        if sci is not None:
            axB.plot([-sci[0], -sci[1]], [y, y], color=style.INK, lw=0.7, solid_capstyle='butt')
            axB.plot([aci[0], aci[1]], [y, y], color=style.INK, lw=0.7, solid_capstyle='butt')
        axB.text(1.02, y, ntxt, va='center', ha='left', fontsize=5.6, color=style.INK2,
                 transform=axB.get_yaxis_transform())
    axB.axvline(0, color=style.INK, lw=0.6)
    axB.set_yticks(ys, [r[0] for r in rows], fontsize=6)
    axB.tick_params(axis='y', length=0)
    axB.set_ylim(ys.min() - 0.6, ys.max() + 0.6)
    axB.set_xlim(-0.7, 1.0)
    tk = [-0.5, -0.25, 0, 0.25, 0.5, 0.75, 1.0]
    axB.set_xticks(tk, [f'{abs(t):g}' for t in tk])
    axB.grid(axis='y', visible=False)
    axB.set_xlabel('share of harmful pairs with $\\varepsilon$ significantly < 0 or > 0\n'
                   '$\\varepsilon = \\log w_{ab} - \\log w_a - \\log w_b$ (multiplicative null)')
    axB.text(-0.03, 1.01, '$\\leftarrow$ synergistic ($\\varepsilon$ < 0)', transform=axB.transData
             if False else axB.get_xaxis_transform(), ha='right', va='bottom', color=style.ORANGE,
             fontsize=6.3, fontweight='bold')
    axB.text(0.03, 1.01, 'antagonistic ($\\varepsilon$ > 0) $\\rightarrow$', transform=axB.get_xaxis_transform(),
             ha='left', va='bottom', color=style.BLUE, fontsize=6.3, fontweight='bold')
    axB.text(-0.05, -0.36,
             'Significance calls differ, so compare directions, not levels:\n'
             '$\\lambda$ PR t-test on 6 replicates; araA $\\times$ araB |$\\varepsilon$| > 1.96 SE (pairs share alleles);\n'
             'yeast P < 0.05 and |$\\varepsilon$| > 0.08 (same sign as on the log scale); model: exact, no noise.\n'
             'Whiskers: 95% CI, exact binomial (assumes independent pairs) or bootstrap over genes (yeast).',
             transform=axB.transAxes, fontsize=5.4, color=style.INK2, va='top', ha='left')
    style.panel_label(axB, 'B', x=-0.52, y=1.06)

    # (C) -----------------------------------------------------------------
    lv = vai['levels']
    order = [('robust', 'robust', style.AQUA, '^'), ('fragile', 'fragile', style.ORANGE, 's'),
             ('native', 'native', style.BLUE, 'o'), ('random', 'random', style.GRAY, 'D')]
    for i, (k, lab, col, mk) in enumerate(order):
        d = lv[k]
        axC.errorbar(i, d['val'], yerr=[[d['val'] - d['lo']], [d['hi'] - d['val']]], fmt=mk, color=col,
                     ms=4.2 if mk != 'D' else 3.4, lw=1.0, capsize=0, mec=col)
    axC.set_xticks(range(4), [o[1] for o in order], fontsize=6)
    axC.set_xlim(-0.5, 3.5)
    axC.plot([-0.15, 1.15], [0.295, 0.295], color=style.INK2, lw=0.6)
    axC.text(0.5, 0.299, 'designed', ha='center', va='bottom', fontsize=6, color=style.INK2)
    axC.set_ylim(0, 0.32)
    axC.grid(axis='x', visible=False)
    axC.set_ylabel('non-robust fraction (single mutants\nwith |$\\Delta$ expression| $\\geq$ 1, EL units)')
    axC.set_title('Yeast promoters, expression-matched', loc='left', fontsize=7)
    c = vai['contrasts']

    def f(v):
        return f'{v[0]:+.3f} [{v[1]:+.3f}, {v[2]:+.3f}]'.replace('-', '−')
    axC.text(-0.12, -0.27, f'robust − fragile {f(c["robust_fragile"])}\nnative − random {f(c["native_random"])}\n'
             f'native \u2212 random, GC-adjusted {f(c["native_random_gc"])}', transform=axC.transAxes, fontsize=5.6,
             color=style.INK2, va='top', ha='left')
    style.panel_label(axC, 'C', x=-0.42)

    style.save(fig, 'fig6')


if __name__ == '__main__':
    main()
