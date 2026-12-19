#!/usr/bin/env python3
"""Analyse results/idea1eq (experiments/idea1_equilibrium.py) against theory/math/idea1_neighbourhoods.md P1-P3.

Per run: mean of each statistic over samples with t*mu >= 2500 (second half of the 5000-mutation clock).
Then mean and standard error over replicate runs. Also the trajectory of Delta nu = neigh_neutral - null_neutral
on the t*mu clock (P2) and the N=50 vs N=500 comparison at equal N*mu (P3).
"""
import csv, glob, math, os, re, sys
from collections import defaultdict
D = os.path.join(os.path.dirname(__file__), '..', 'results', 'idea1eq')
COLS = ['mean_fitness', 'frac_optimal', 'neigh_neutral', 'null_neutral', 'neigh_better', 'null_better',
        'neigh_mean_fitness', 'null_mean_fitness', 'rob_same_phenotype', 'rob_same_topology', 'n_genotypes']

def f(x):
    try: return float(x)
    except ValueError: return math.nan

def ms(v):
    v = [x for x in v if not math.isnan(x)]
    n = len(v); m = sum(v) / n
    se = math.sqrt(sum((x - m) ** 2 for x in v) / (n - 1) / n) if n > 1 else math.nan
    return m, se, n

runs = defaultdict(list); traj = defaultdict(lambda: defaultdict(list))
for p in sorted(glob.glob(os.path.join(D, 'N*_mu*_rep*.stats.tsv'))):
    N, mu, rec, rep = re.match(r'N(\d+)_mu([\d.]+)_(\w+)_rep(\d+)', os.path.basename(p)).groups()
    N = int(N); mu = float(mu)
    rows = list(csv.DictReader(open(p), delimiter='\t'))
    acc = defaultdict(list)
    for r in rows:
        tmu = int(r['generation']) * mu
        dn = f(r['neigh_neutral']) - f(r['null_neutral'])
        if not math.isnan(dn): traj[(N, mu, rec)][round(tmu)].append(dn)
        if tmu >= 2500:
            for c in COLS: acc[c].append(f(r[c]))
            acc['dnu'].append(dn); acc['db'].append(f(r['neigh_better']) - f(r['null_better']))
    runs[(N, mu, rec)].append({c: sum(x for x in v if not math.isnan(x)) / max(1, sum(not math.isnan(x) for x in v))
                               for c, v in acc.items()})

out = []
P = lambda *a: out.append(' '.join(str(x) for x in a))
P('# Equilibrium from an optimal genotype, T = 5000/mu; per-run means over t*mu >= 2500; mean (se) over runs')
P('# U = mu (mutations per genome per generation). P1 prediction for NU >= 10, clonal: neigh_neutral 0.992,'
  ' neigh_mean_fitness 0.998, mean_fitness exp(-0.008 U)')
hdr = ['N', 'mu', 'NU', 'recomb', 'runs', 'mean_fit', 'pred_fit', 'neigh_neutral', 'null_neutral', 'dnu', 'db',
       'neigh_mean_fit', 'frac_optimal']
P('\t'.join(hdr))
for k in sorted(runs, key=lambda k: (k[2], k[0] * k[1], k[0])):
    N, mu, rec = k; R = runs[k]
    def g(c, d=4):
        m, se, n = ms([r[c] for r in R]); return '%.*f(%.*f)' % (d, m, d, se)
    P('\t'.join([str(N), '%g' % mu, '%g' % (N * mu), rec, str(len(R)), g('mean_fitness', 5), '%.5f' % math.exp(-0.008 * mu),
                 g('neigh_neutral'), g('null_neutral'), g('dnu'), g('db'), g('neigh_mean_fitness'), g('frac_optimal', 3)]))

P('\n# P3: equal N*mu, N = 50 vs N = 500 (Welch t on per-run dnu)')
for rec in ('none', 'crossover'):
    for a, b in (((50, 0.2), (500, 0.02)), ((50, 2.0), (500, 0.2))):
        x = [r['dnu'] for r in runs[(a[0], a[1], rec)]]; y = [r['dnu'] for r in runs[(b[0], b[1], rec)]]
        (mx, sx, _), (my, sy, _) = ms(x), ms(y)
        t = (mx - my) / math.sqrt(sx ** 2 + sy ** 2)
        P('%s NU=%g: N50 %.4f(%.4f)  N500 %.4f(%.4f)  diff %.4f  t=%.2f' % (rec, a[0] * a[1], mx, sx, my, sy, mx - my, t))

P('\n# P2: Delta nu trajectory on the t*mu clock (mean over runs)')
for k in sorted(traj, key=lambda k: (k[2], k[0] * k[1], k[0])):
    T = traj[k]
    P('%s N%d mu%g: ' % (k[2], k[0], k[1]) + ' '.join('%d:%.3f' % (t, sum(v) / len(v)) for t, v in sorted(T.items())[::2]))
txt = '\n'.join(out); print(txt)
open(os.path.join(D, 'analysis.txt'), 'w').write(txt + '\n')
