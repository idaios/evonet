#!/usr/bin/env python3
"""Idea 1 without the adaptation confound (review, Dec 2026).

The main grid mixed populations still climbing with populations at the optimum. Here every
population starts at an optimal genotype (results/idea1eq/above.gen, d = 0) and evolves for
T = 5000/mu generations, i.e. 5000 mutations per lineage, several times the correlation
time of the neutral walk on the optimal plateau (theory/math/idea1_neighbourhoods.md).
Neighbourhoods of 100 individuals and their neutral-walk nulls are scored 20 times per run,
so convergence on the t*mu clock can be checked. Settings as the grid: n 10, bits 10,
target 1100110011, s 5, p 1.

    python3 experiments/idea1_equilibrium.py --jobs 2
"""
import argparse, os, subprocess
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
OUT = os.path.join(ROOT, 'results', 'idea1eq')
BIN = os.path.join(OUT, 'evonet')
START = os.path.join(OUT, 'above.gen')
CLOCK = 5000

CONDS = [(50, mu) for mu in (0.002, 0.02, 0.2, 2)] + [(500, mu) for mu in (0.02, 0.2)]


def job(N, mu, rec, rep):
    name = 'N%d_mu%g_%s_rep%02d' % (N, mu, rec, rep)
    if os.path.exists(os.path.join(OUT, name + '.info.txt')):
        return
    init = os.path.join(OUT, 'init_N%d.txt' % N)
    if not os.path.exists(init):
        g = open(START).read().strip()
        open(init, 'w').write((g + '\n') * N)
    T = int(round(CLOCK / mu))
    cmd = ['nice', '-n', '10', BIN, '-N', N, '-n', 10, '-bits', 10, '-mu', mu, '-s', 5, '-p', 1,
           '-target', '1100110011', '-generations', T, '-freq', T // 20, '-init_file', init,
           '-neigh', 100, '-null_walk', 10000, '-seed', 1000 + rep, '-out', os.path.join(OUT, name)]
    if rec != 'none':
        cmd += ['-recomb', 0.5, '-recomb_mode', rec]
    subprocess.check_call([str(c) for c in cmd], stdout=subprocess.DEVNULL)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--jobs', type=int, default=2)
    ap.add_argument('--reps', type=int, default=10)
    a = ap.parse_args()
    J = [(N, mu, rec, r) for N, mu in CONDS for rec in ('none', 'crossover') for r in range(a.reps)]
    J.sort(key=lambda j: -j[0] / j[1])          # longest first
    with ThreadPoolExecutor(a.jobs) as ex:
        list(ex.map(lambda j: job(*j), J))
    print('done', len(J))


if __name__ == '__main__':
    main()
