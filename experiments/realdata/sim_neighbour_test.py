#!/usr/bin/env python3
"""Simulation counterpart of the GFP tests T2 and T3 (analyze_gfp.py).

T2: is a genotype more robust than its neutral one-step neighbours?  For a focal
optimal genotype g: D = E_m[P(x harmful | m)] - P(x harmful | g), m a random
neutral single mutant of g, x a random mutation (both drawn from the mutation
model's site weights).  D > 0 means the neighbours are less robust.
T3: P(a double mutant made of two individually neutral mutations is harmful).

Compared: genotypes sampled from evolved populations at mutation-selection
equilibrium, and the same genotypes after a neutral walk (uniform over the
neutral set: the null that evolution does not prefer any neighbourhood).

Settings as the idea-1 equilibrium runs (n 10, target 1100110011, s 5, p 1, clonal,
T = 5000/mu), bits 10 (start results/idea1eq/above.gen) and bits 6 (start: a random
optimal genotype).  Populations are sampled at five times in the second half of each run
(8 optimal genotypes each), so one snapshot cannot dominate a run.

    python3 experiments/realdata/sim_neighbour_test.py --jobs 4
"""
import argparse, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'theory', 'math', 'scripts'))
import netdyn_lib as nl  # noqa: E402

OUT = os.path.join(ROOT, 'results', 'realdata', 'sim')
BIN = os.path.join(ROOT, 'evonet')
START = os.path.join(ROOT, 'results', 'idea1eq', 'above.gen')
CONDS = [(10, 500, 0.2), (10, 50, 0.02), (10, 500, 0.02), (6, 500, 0.2)]
REPS, SAMPLE, WALK = 5, 8, 10000
SNAPS = (0.6, 0.7, 0.8, 0.9, 1.0)


def start_genotype(bits):
    if bits == 10:
        return open(START).read().strip()
    m = nl.Model(bits=bits)
    rng = np.random.default_rng(bits)
    while True:
        r1, r2 = m.random_genotypes(1, rng)
        if m.eval(r1, r2)[1][0] == 0:
            return ' '.join(str(v) for v in np.r_[r1[0], r2[0]])


def run(bits, N, mu, rep):
    name = os.path.join(OUT, 'b%d_N%d_mu%g_rep%02d' % (bits, N, mu, rep))
    T = int(round(5000 / mu))
    if not os.path.exists(name + '.pop.tsv'):
        init = os.path.join(OUT, 'init_b%d_N%d.txt' % (bits, N))
        if not os.path.exists(init):
            open(init, 'w').write((start_genotype(bits) + '\n') * N)
        cmd = ['nice', '-n', '10', BIN, '-N', N, '-n', 10, '-bits', bits, '-mu', mu, '-s', 5, '-p', 1,
               '-target', '1100110011', '-generations', T, '-freq', T, '-dump_freq', T // 10,
               '-init_file', init, '-seed', 7000 + rep, '-out', name]
        subprocess.check_call([str(c) for c in cmd], stdout=subprocess.DEVNULL)
    return name + '.pop.tsv', T


def stats_for(m, w, r1, r2):
    """(nu_g, P(harm|g), E_m P(harm|m), P(double of two neutral singles harmful))"""
    _, d1 = m.single_mutants(r1, r2)
    _, d2 = m.double_mutants(r1, r2)
    neut = d1 == 0
    harm_g = w[~neut].sum()                                # P(x harmful | g)
    wn = w * neut
    # P(x harmful | m) for each neutral m = sum_x w_x [d2[m,x] > 0]; mutating the same
    # site twice restores g (d2 diagonal = g's own distance 0), as in the GFP pairs it is excluded
    H = (d2 > 0).astype(float)
    np.fill_diagonal(H, 0.0)
    wx = np.tile(w, (m.L, 1)); np.fill_diagonal(wx, 0.0)
    harm_m = (H * wx).sum(1) / wx.sum(1)
    harm_nb = (wn * harm_m).sum() / wn.sum()
    pair = np.outer(wn, wn); np.fill_diagonal(pair, 0.0)
    nn_harm = (pair * H).sum() / pair.sum()
    return neut @ w, harm_g, harm_nb, nn_harm


def neutral_walk(m, w, r1, r2, steps, rng):
    sites = rng.choice(m.L, size=steps, p=w)
    for s in sites:
        a, b = m.mutate_site(r1, r2, s)
        if m.eval(a, b)[1][0] == 0:
            r1, r2 = a, b
    return r1, r2


def analyse(path, T, bits, seed):
    m = nl.Model(bits=bits)
    w = m.site_weights(); w = w / w.sum()
    allpop = nl.read_pop(path)
    rng = np.random.default_rng(seed)
    res, fo, distinct = [], [], set()
    for f in SNAPS:
        g = int(round(f * T))
        sel = allpop['generation'] == g
        pop = {k: v[sel] for k, v in allpop.items()}
        opt = np.flatnonzero(pop['dist'] == 0)
        fo.append(len(opt) / len(pop['dist']))
        for i in rng.choice(opt, size=min(SAMPLE, len(opt)), replace=False):
            r1, r2 = pop['r1'][i], pop['r2'][i]
            distinct.add((g, tuple(r1), tuple(r2)))
            e = stats_for(m, w, r1, r2)
            n1, n2 = neutral_walk(m, w, r1, r2, WALK, rng)
            res.append(e + stats_for(m, w, n1, n2))
    return np.array(res), np.mean(fo), len(distinct)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--jobs', type=int, default=4)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    jobs = [(b, N, mu, r) for b, N, mu in CONDS for r in range(REPS)]
    with ThreadPoolExecutor(a.jobs) as ex:
        runs = list(ex.map(lambda j: run(*j), jobs))
    lines = ['# T2/T3 in the network model: evolved optimal genotypes vs neutral-walk null',
             f'# {SAMPLE} optimal genotypes at each of {len(SNAPS)} times (0.6-1.0 T) per run, {REPS} runs, walk {WALK}',
             '# D = P(x harmful | neutral neighbour) - P(x harmful | genotype); Drel = D / P(x harmful | genotype)',
             '# NN = P(double of two neutral mutations harmful); NNrel = NN / (1 - nu); mean (SE over runs)',
             'bits N    mu     frac_opt distinct nu_evol         nu_null         D_evol             D_null             '
             'Drel_evol        Drel_null        NN_evol  NN_null  NNrel_evol NNrel_null']
    f = lambda v: f'{v.mean():+.4f} ({v.std(ddof=1) / np.sqrt(len(v)):.4f})'
    for b, N, mu in CONDS:
        per = []
        for (b_, n_, mu_, r), (path, T) in zip(jobs, runs):
            if (b_, n_, mu_) == (b, N, mu):
                res, fo, nd = analyse(path, T, b, 11 * r + 1)
                ev, nu_ = res[:, :4], res[:, 4:]
                row = [ev[:, 0].mean(), nu_[:, 0].mean(), (ev[:, 2] - ev[:, 1]).mean(), (nu_[:, 2] - nu_[:, 1]).mean(),
                       ((ev[:, 2] - ev[:, 1]) / ev[:, 1]).mean(), ((nu_[:, 2] - nu_[:, 1]) / nu_[:, 1]).mean(),
                       ev[:, 3].mean(), nu_[:, 3].mean(), (ev[:, 3] / (1 - ev[:, 0])).mean(),
                       (nu_[:, 3] / (1 - nu_[:, 0])).mean(), fo, nd]
                per.append(row)
        P = np.array(per)
        lines.append(f'{b:<4d} {N:<4d} {mu:<6g} {P[:, 10].mean():.3f}    {P[:, 11].mean():5.1f}   '
                     f'{f(P[:, 0])} {f(P[:, 1])} {f(P[:, 2])}   {f(P[:, 3])}   {f(P[:, 4])} {f(P[:, 5])} '
                     f'{P[:, 6].mean():.4f}   {P[:, 7].mean():.4f}   {P[:, 8].mean():.3f}      {P[:, 9].mean():.3f}')
    txt = '\n'.join(lines)
    print(txt)
    open(os.path.join(OUT, 'analysis_sim.txt'), 'w').write(txt + '\n')


if __name__ == '__main__':
    main()
