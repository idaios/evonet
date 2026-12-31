#!/usr/bin/env python3
"""Summarise the reruns of Papadadonakis et al. 2024 (see run_paper2024.py).

    python3 experiments/paper2024/analyze_paper2024.py [fig4 fig6 ...]

Writes results/paper2024/analysis_<fig>.txt and prints them.
"""
import glob, json, math, os, statistics as st, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
RUNS = os.path.join(ROOT, 'results', 'paper2024', 'runs')
LEVELS = [math.exp(-math.sqrt(d) / 5) for d in range(10, -1, -1)]   # 0.531 ... 1 (legacy fitness)


def load(an, arm, cond='*'):
    out = {}
    for f in sorted(glob.glob(os.path.join(RUNS, an, arm, cond, 'rep*', 'summary.json'))):
        d = json.load(open(f))
        out.setdefault(d['cond'], []).append(d)
    return out


def q(xs, p):
    xs = sorted(xs)
    if not xs:
        return float('nan')
    k = (len(xs) - 1) * p
    lo, hi = math.floor(k), math.ceil(k)
    return xs[lo] + (xs[hi] - xs[lo]) * (k - lo)


def level_of(f):
    """Index of the highest legacy fitness level reached by mean fitness f (tolerance 0.002)."""
    i = 0
    for j, L in enumerate(LEVELS):
        if f >= L - 0.002:
            i = j
    return i


def fig4(lines):
    lines.append('Fig 4: robustness to 15 mutations by population fitness level')
    lines.append('  per run: mean robustness over samples at each level; then median [IQR] over runs')
    for arm, tk, ek in (('L', 'topo_rob', 'expr_rob'), ('Lscript', 'topo_rob', 'expr_rob'), ('V', 'rob_same_topology', 'rob_same_phenotype')):
        runs = load('fig4', arm).get('rob15', [])
        if not runs:
            continue
        lines.append('  %s (%d runs)%s' % (ARMNAME[arm], len(runs),
                     '' if arm != 'V' else ', 3000 generations after reaching 0.95 included'))
        lines.append('    level  fitness  runs   expression robustness     topology robustness')
        for li, L in enumerate(LEVELS):
            T, E = [], []
            for d in runs:
                f, t, e = d['mean_fitness'], d.get(tk) or [], d.get(ek) or []
                n = min(len(f), len(t), len(e))
                sel = [i for i in range(n) if level_of(f[i]) == li and t[i] is not None and e[i] is not None]
                if sel:
                    T.append(st.mean(t[i] for i in sel))
                    E.append(st.mean(e[i] for i in sel))
            if T:
                lines.append('    d=%-2d   %.3f   %4d   %.3f [%.3f,%.3f]     %.3f [%.3f,%.3f]' % (
                    10 - li, L, len(T), q(E, .5), q(E, .25), q(E, .75), q(T, .5), q(T, .25), q(T, .75)))
        if arm == 'V':
            from scipy.stats import wilcoxon
            lines.append('    after reaching 0.95, 500-generation windows: median over runs of the window mean')
            W = {k: [] for k in ('t', 'e')}
            for d in runs:
                t0 = d['end_gen'] - 3000
                wt, we = [], []
                for w in range(6):
                    sel = [i for i, g in enumerate(d['gen']) if t0 + 500 * w < g <= t0 + 500 * (w + 1)
                           and d[tk][i] is not None]
                    wt.append(st.mean(d[tk][i] for i in sel)); we.append(st.mean(d[ek][i] for i in sel))
                W['t'].append(wt); W['e'].append(we)
            for k, lab in (('t', 'topology  '), ('e', 'expression')):
                cols = list(zip(*W[k]))
                up = sum(r[-1] > r[0] for r in W[k])
                lines.append('      %s %s   last vs first window: %d/%d runs up, Wilcoxon p = %.2g' % (
                    lab, ' '.join('%.3f' % q(c, .5) for c in cols), up, len(W[k]),
                    wilcoxon([r[-1] for r in W[k]], [r[0] for r in W[k]]).pvalue))

CAP = 99990
ARMNAME = {'L': 'archived code', 'Lscript': 'archived code, start file of the archived scripts',
           'Vpc': 'version 2, control-bit rate 0.043 (archived effective rate)', 'Vgrn_pc': 'v2 GRN, exp(-sqrt(d)/5), control-bit rate 0.043',
           'Vgrn_load': 'v2 GRN, exp(-sqrt(d)/5), 3000 generations past 0.95', 'Vdirect_p0.5_N2000': 'v2 no GRN, exp(-sqrt(d)/5), N 2000', 'V': 'version 2', 'Lrow': 'archived code, row swapping',
           'Lsimple': 'archived fitnessSimple (no GRN, exp(-d^2/5))',
           'Vgrn_p0.5': 'v2 GRN, exp(-sqrt(d)/5)', 'Vgrn_p2': 'v2 GRN, exp(-d^2/5)',
           'Vdirect_p0.5': 'v2 no GRN, exp(-sqrt(d)/5)', 'Vdirect_p2': 'v2 no GRN, exp(-d^2/5)',
           'Vdirect_site': 'v2 no GRN, exp(-sqrt(d)/5), same mutation rate per site (mu/60), 3000 generations past 0.95',
           'Vgrn_neigh': 'v2 GRN, exp(-sqrt(d)/5), 3000 generations past 0.95, neighbourhood vs neutral-walk null'}


def mq(xs, d=0):
    """median [IQR] and mean (se)"""
    xs = [x for x in xs if x is not None]
    if not xs:
        return 'NA'
    se = st.stdev(xs) / math.sqrt(len(xs)) if len(xs) > 1 else float('nan')
    return '%.*f [%.*f, %.*f]  mean %.*f (%.*f)' % (d, q(xs, .5), d, q(xs, .25), d, q(xs, .75), d, st.mean(xs), d, se)


def t_level(d, L):
    for g, f in zip(d['gen'], d['mean_fitness']):
        if f is not None and f >= L - 0.002:
            return g
    return None


def fig2(lines):
    from scipy.stats import mannwhitneyu
    lines.append('Fig 2, Fig 3 and the distinct-network claim: N 100, mu 0.005, 15,000 generations, paper start')
    lines.append('  networks = exact interaction matrices sampled every 10 generations (as analyze_matrix_output.R)')
    lines.append('  note: N 100 x mu 0.005 x 15,000 generations = ~7,500 mutation events per run, an upper bound on new networks')
    lines.append('  published: one run 0.531 -> 0.707 in steps; 14 networks above N/2 on one plateau;'
                 ' 17,110 distinct networks with selection vs 5,105 neutral')
    for arm in ('L', 'Lscript', 'V', 'Vpc'):
        R = {c: v for c, v in load('fig2', arm).items()}
        if not R:
            continue
        lines.append('  %s' % ARMNAME[arm])
        for c in ('sel1', 'sel0'):
            runs = R.get(c, [])
            lines.append('    %s (%d runs)' % ({'sel1': 'selection', 'sel0': 'neutral'}[c], len(runs)))
            lines.append('      final mean fitness   %s' % mq([d['mean_fitness'][-1] for d in runs], 3))
            lines.append('      fitness levels gained %s' % mq([level_of(d['mean_fitness'][-1]) for d in runs], 1))
            lines.append('      runs gaining >= 3 levels: %d' % sum(level_of(d['mean_fitness'][-1]) >= 3 for d in runs))
            lines.append('      distinct networks    %s' % mq([d['distinct_networks'] for d in runs]))
            lines.append('      networks > N/2       %s' % mq([d['n_hubs'] for d in runs], 1))
            ph = []
            for d in runs:
                lev = {g: level_of(f) for g, f in zip(d['gen'], d['mean_fitness'])}
                idx = [i for i, g in enumerate(d['hub_gen']) if lev.get(g) == 2]   # d = 8 plateau (0.568), as Fig 3
                if idx:
                    ph.append(sum(max(tr[i] for i in idx) > 0.5 for tr in d['hub_freq']))
            if ph:
                lines.append('      networks > N/2 on the d=8 plateau (Fig 3): %s; runs reaching it %d' % (mq(ph, 1), len(ph)))
        a = [d['distinct_networks'] for d in R.get('sel1', [])]
        b = [d['distinct_networks'] for d in R.get('sel0', [])]
        if a and b:
            lines.append('    selection/neutral ratio of medians %.2f; Mann-Whitney p = %.2g' % (
                q(a, .5) / q(b, .5), mannwhitneyu(a, b).pvalue))


def steps_table(lines, an, arms, conds, label):
    for arm in arms:
        R = load(an, arm)
        if not R:
            continue
        lines.append('  %s' % ARMNAME[arm])
        lines.append('    %-10s runs capped  time to 0.95: median [IQR] mean (se)' % label)
        for c in conds:
            runs = R.get(c, [])
            if not runs:
                continue
            e = [d['end_gen'] for d in runs]
            lines.append('    %-10s %4d %4d   %s' % (c, len(runs), sum(x >= CAP for x in e), mq(e)))
        lines.append('    mean generations per fitness step (level k-1 -> k; legacy levels exp(-sqrt(d)/5))')
        lines.append('    %-10s ' % label + ' '.join('%7s' % ('d%d' % (10 - k)) for k in range(1, 11)))
        for c in conds:
            runs = R.get(c, [])
            if not runs:
                continue
            row = []
            for k in range(1, 11):
                dt = []
                for d in runs:
                    a, b = t_level(d, LEVELS[k - 1]), t_level(d, LEVELS[k])
                    if a is not None and b is not None:
                        dt.append(b - a)
                row.append('%7.0f' % st.mean(dt) if dt else '     NA')
            lines.append('    %-10s ' % c + ' '.join(row))


def s1(lines):
    from scipy.stats import spearmanr
    lines.append('Fig S1: mutation rate vs time between fitness steps (N 500, clonal, paper start, stop at 0.95)')
    lines.append('  published: time between steps decreases with mu, mostly in the first step')
    conds = ['mu0.05', 'mu0.1', 'mu0.15', 'mu0.2', 'mu0.25']
    steps_table(lines, 's1', ('L', 'V', 'Vpc'), conds, 'mu')
    for arm in ('L', 'V', 'Vpc'):
        R = load('s1', arm)
        x, y = [], []
        for c in conds:
            for d in R.get(c, []):
                x.append(float(c[2:])); y.append(d['end_gen'])
        if not x:
            continue
        r = spearmanr(x, y)
        lines.append('  %s: Spearman rho(mu, time to 0.95) = %.2f, p = %.2g' % (arm, r.statistic, r.pvalue))


def s2(lines):
    from scipy.stats import kruskal, mannwhitneyu
    lines.append('Fig S2/S4: recombination rate vs time to 0.95 (N 500, mu 0.05, paper start)')
    lines.append('  published: intermediate rates fastest, 0.15 fastest; S4: R1R2 faster than / similar to row swapping')
    conds = ['rr0', 'rr0.05', 'rr0.1', 'rr0.15', 'rr0.2', 'rr0.25']
    steps_table(lines, 's2', ('L', 'Lrow', 'V'), conds, 'rate')
    for arm in ('L', 'Lrow', 'V'):
        R = load('s2', arm)
        g = [[d['end_gen'] for d in R[c]] for c in conds if c in R]
        lines.append('  %s: Kruskal-Wallis across rates p = %.2g' % (arm, kruskal(*g).pvalue))
        if 'rr0.15' in R:
            for c in conds:
                if c in R and c != 'rr0.15':
                    lines.append('      rr0.15 vs %-7s Mann-Whitney p = %.2g' % (c, mannwhitneyu(
                        [d['end_gen'] for d in R['rr0.15']], [d['end_gen'] for d in R[c]]).pvalue))
            from scipy.stats import spearmanr
            nz = [c for c in conds if c in R and c != 'rr0']
            g = [[d['end_gen'] for d in R[c]] for c in nz]
            others = [x for c in nz if c != 'rr0.15' for x in (d['end_gen'] for d in R[c])]
            xs = [float(c[2:]) for c in nz for _ in R[c]]
            lines.append('      rates > 0 only: Kruskal-Wallis p = %.2g; Spearman rho(rate, time) = %.2f (p = %.2g);'
                         ' 0.15 vs other rates > 0 pooled: Mann-Whitney p = %.2g' % (
                         kruskal(*g).pvalue, spearmanr(xs, [x for gg in g for x in gg]).statistic,
                         spearmanr(xs, [x for gg in g for x in gg]).pvalue,
                         mannwhitneyu([d['end_gen'] for d in R['rr0.15']], others).pvalue))


def s3(lines):
    from scipy.stats import mannwhitneyu
    lines.append('Fig S3: optimum vector x recombination (N 500, mu 0.05, rate 0 vs 0.05)')
    lines.append('  published: 1111111111 and 1111100000 faster with recombination; 1100110011 and 1010101010 slower')
    lines.append('  (optimum as written in the paper; legacy reads it right to left, v2 was given the reversed string)')
    lines.append('  Bonferroni over the 8 tests: significant if p < 0.00625')
    for arm in ('L', 'V'):
        R = load('s3', arm)
        lines.append('  %s' % ARMNAME[arm])
        lines.append('    optimum       time no recomb       time recomb        diff (no - recomb) mean (se)   MW p')
        for opt in ('1111111111', '1111100000', '1100110011', '1010101010'):
            a = [d['end_gen'] for d in R.get('opt%s_rr0' % opt, [])]
            b = [d['end_gen'] for d in R.get('opt%s_rr0.05' % opt, [])]
            if a and b:
                se = math.sqrt(st.variance(a) / len(a) + st.variance(b) / len(b))
                lines.append('    %s  %6.0f (%4.0f)  %6.0f (%4.0f)   %+7.0f (%4.0f)   %.2g' % (
                    opt, st.mean(a), st.stdev(a) / math.sqrt(len(a)), st.mean(b), st.stdev(b) / math.sqrt(len(b)),
                    st.mean(a) - st.mean(b), se, mannwhitneyu(a, b).pvalue))


def fig5(lines):
    lines.append('Fig 5: open (expressed) non-key genes by fitness level (N 500, mu 0.05, 5 key genes of 10)')
    lines.append('  published: rises to ~4.3 near 0.98, falls to ~3.9 at 0.99 ("discarded at the optimum")')
    lines.append('  statistic: mean number of the 5 non-key genes whose expression is 1 (extract.c); per run mean'
                 ' within each level, then median [IQR] over runs')
    lev5 = [math.exp(-math.sqrt(d) / 5) for d in range(5, -1, -1)]
    for arm, key in (('L', 'open_nonkey'), ('Lscript', 'open_nonkey'), ('V', 'mean_open_nonkey')):
        runs = load('fig5', arm).get('k5', [])
        lines.append('  %s (%d runs)%s' % (ARMNAME[arm], len(runs), '' if arm != 'V' else
                     '; 3000 generations after reaching 0.95 shown separately'))
        for li, L in enumerate(lev5):
            X = []
            for d in runs:
                f, o = d['mean_fitness'], d[key]
                stop = d['end_gen'] - (3000 if arm == 'V' else 0)
                sel = [o[i] for i in range(min(len(f), len(o))) if o[i] is not None and d['gen'][i] <= stop and
                       max(j for j, LL in enumerate(lev5) if f[i] >= LL - 0.002) == li] if True else []
                if sel:
                    X.append(st.mean(sel))
            if X:
                lines.append('    d=%d  fitness %.3f  runs %3d  open non-key %.2f [%.2f, %.2f]' % (
                    5 - li, L, len(X), q(X, .5), q(X, .25), q(X, .75)))
        if arm == 'V':
            for lab, lo, hi in (('first 500 gens after 0.95', 0, 500), ('last 500 of 3000 after 0.95', 2500, 3000)):
                X = []
                for d in runs:
                    t0 = d['end_gen'] - 3000
                    sel = [o for g, o in zip(d['gen'], d[key]) if o is not None and t0 + lo < g <= t0 + hi]
                    if sel:
                        X.append(st.mean(sel))
                lines.append('    %-28s open non-key %.2f [%.2f, %.2f]; runs >= 1: %d/%d; max %.2f' % (
                    lab, q(X, .5), q(X, .25), q(X, .75), sum(x >= 1 for x in X), len(X), max(X)))


def fig6(lines):
    lines.append('Fig 6: generations to mean fitness 0.95, GRN vs no GRN (N 500, clonal, 100 runs each)')
    lines.append('  published: no-GRN ~50 generations at 0.05 rising to the 100,000 cap at 0.10; GRN ~5,000 -> 3,000')
    lines.append('  equilibrium mean fitness without GRN ~ exp(-mu): 0.95 is reachable only for mu < 0.051 (load)')
    conds = ['mu0.05', 'mu0.06', 'mu0.07', 'mu0.08', 'mu0.09', 'mu0.1']
    for arm in ('L', 'Lsimple', 'Vgrn_p0.5', 'Vdirect_p0.5', 'Vgrn_p2', 'Vdirect_p2', 'Vgrn_pc', 'Vdirect_p0.5_N2000', 'Vgrn_load',
                'Vdirect_site', 'Vgrn_neigh'):
        R = load('fig6', arm)
        if not R:
            continue
        lines.append('  %s' % ARMNAME[arm])
        for c in conds:
            runs = R.get(c, [])
            e = [d['end_gen'] for d in runs]
            extra = ''
            if runs and 'frac_optimal' in runs[0]:
                t = []
                for d in runs:
                    tt = next((g for g, x in zip(d['gen'], d['frac_optimal']) if x is not None and x > 0.5), None)
                    t.append(tt)
                ok = [x for x in t if x is not None]
                extra = '   >50%% optimal: %d/%d runs, median %s' % (len(ok), len(t), '%.0f' % q(ok, .5) if ok else 'NA')
            if runs and 'mean_fitness' in runs[0]:
                cap = [d for d in runs if d['end_gen'] >= CAP]
                if cap:   # equilibrium of capped runs: second half of the run
                    m = [st.mean(f for g, f in zip(d['gen'], d['mean_fitness']) if g > 50000) for d in cap]
                    sd = [st.stdev([f for g, f in zip(d['gen'], d['mean_fitness']) if g > 50000]) for d in cap]
                    extra += '   capped runs: mean fitness %.4f, sd between generations %.4f (exp(-mu) = %.4f)' % (
                        st.mean(m), st.mean(sd), math.exp(-float(c[2:])))
                if arm in ('Vgrn_load', 'Vgrn_neigh', 'Vdirect_site'):
                    ok = [d for d in runs if d['end_gen'] < CAP]
                    m = [st.mean(f for g, f in zip(d['gen'], d['mean_fitness']) if g > d['end_gen'] - 3000) for d in ok]
                    extra += '   mean fitness over the 3000 generations past 0.95 (%d runs): %.5f (se %.5f; exp(-mu) = %.4f)' % (
                        len(m), st.mean(m), st.stdev(m) / math.sqrt(len(m)), math.exp(-float(c[2:])))
                if arm == 'Vgrn_neigh':
                    for col in ('neigh_worse', 'null_worse'):
                        v = [st.mean(x for g, x in zip(d['gen'], d[col]) if g > d['end_gen'] - 3000 and x is not None)
                             for d in ok]
                        extra += '   %s %.4f (se %.4f)' % (col, st.mean(v), st.stdev(v) / math.sqrt(len(v)))
            lines.append('    %-7s capped %3d/%3d  median %7.0f [%7.0f, %7.0f]%s' % (
                c, sum(x >= CAP for x in e), len(e), q(e, .5), q(e, .25), q(e, .75), extra))


def main():
    figs = sys.argv[1:] or ['fig2', 's1', 's2', 's3', 'fig4', 'fig5', 'fig6']
    for fg in figs:
        lines = []
        globals()[fg](lines)
        txt = '\n'.join(lines) + '\n'
        open(os.path.join(ROOT, 'results', 'paper2024', 'analysis_%s.txt' % fg), 'w').write(txt)
        print(txt)


if __name__ == '__main__':
    main()
