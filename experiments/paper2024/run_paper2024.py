#!/usr/bin/env python3
"""Rerun the simulation analyses of Papadadonakis, Kioukis, Karageorgiou & Pavlidis 2024
(PeerJ 12:e17918, doi:10.7717/peerj.17918) with

  L  the archived code (legacy/, identical to Zenodo 10.5281/zenodo.11215048), built with
     its own commented-out per-generation output calls re-enabled behind LEGACY_OUT
     (evolution unchanged: fitness trajectories are byte-identical to the unpatched build);
  V  evonet version 2 with the same settings (fitness exp(-sqrt(d)/5) = -p 0.5);
  F  fair variants where the 2024 comparison was confounded (Fig. 6).

Every run writes summary.json in its folder; large raw files are reduced and deleted.

    python3 experiments/paper2024/run_paper2024.py --list
    python3 experiments/paper2024/run_paper2024.py --only fig6,fig2 --jobs 5
"""
import argparse, json, os, shutil, subprocess, sys, zlib
from concurrent.futures import ThreadPoolExecutor, as_completed

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
OUT = os.path.join(ROOT, 'results', 'paper2024', 'runs')
BUILD = os.path.join(ROOT, 'results', 'paper2024', 'build', 'outputs')
LEG = os.path.join(BUILD, 'evonet')
LEG_SIMPLE = os.path.join(BUILD, 'fitnessSimple')
V2 = os.path.join(ROOT, 'evonet')
# v2 build with the rob_same_topology column (Fig. 4); same evolution as V2
V2ROB = os.path.join(ROOT, 'results', 'paper2024', 'build', 'evonet_v2rob')
GSL = os.environ.get('GSL_PREFIX', '/home/pavlos/miniforge3/envs/bench')
N_GENES = 10
# effective control-bit rate of the archived code: 1/30 ordinary flips of bit 0 plus 1% 1->0 flips
PC_LEG = 0.043

# ---------------------------------------------------------------- legacy build
PATCH_OLD = """/*
\t    extract_gene_dependancies_matrix_generation(matrixOutput, i%2);
            extract_discrete_generation(discreteOutput,i%2);
"""
PATCH_NEW = """\t    if (getenv("LEGACY_OUT") && strchr(getenv("LEGACY_OUT"),'m')) extract_gene_dependancies_matrix_generation(matrixOutput, i%2);
            if (getenv("LEGACY_OUT") && strchr(getenv("LEGACY_OUT"),'d')) extract_discrete_generation(discreteOutput,i%2);
            if (getenv("LEGACY_OUT") && strchr(getenv("LEGACY_OUT"),'o')) extract_open_non_network(generation_array[i%2],key_genes);
/*
"""
SOURCES = ('evo_net_list.c creators.c events.c extract.c generation_fit.c generation_no_fit.c '
           'mathss.c maturity.c robustness.c').split()


def build_legacy():
    """Copy legacy/ and re-enable its output calls (output only; logic unchanged)."""
    if os.path.exists(LEG) and os.path.exists(LEG_SIMPLE):
        return
    if not os.path.exists(BUILD):
        shutil.copytree(os.path.join(ROOT, 'legacy'), BUILD)
    p = os.path.join(BUILD, 'evo_net_list.c')
    s = open(p).read()
    if 'LEGACY_OUT' not in s:
        assert s.count(PATCH_OLD) == 1, 'legacy source differs from the archived version'
        s = '#include <string.h>\n#include <stdlib.h>\n' + s.replace(PATCH_OLD, PATCH_NEW)
        open(p, 'w').write(s)
    cc = ['gcc', '-w', '-O3', '-fcommon', '-I' + GSL + '/include']
    ld = ['-L' + GSL + '/lib', '-Wl,-rpath,' + GSL + '/lib', '-lgsl', '-lgslcblas', '-lm']
    subprocess.check_call(cc + ['-fopenmp'] + SOURCES + ['-o', 'evonet'] + ld + ['-lpthread'], cwd=BUILD)
    subprocess.check_call(cc + ['fitnessSimple.c', '-o', 'fitnessSimple'] + ld, cwd=BUILD)


# ---------------------------------------------------------------- start files
def start_paper(N):
    """Paper's description: cis closed (R1 control bit 0), trans activators (R2 control bit 1).
    R1 = 10 (0b1010), R2 = 11 (0b1011): binding bits 101 as in legacy/write_file.R."""
    return ''.join(' '.join(['10'] * N_GENES + ['11'] * N_GENES) + '\n' for _ in range(N))


def start_script():
    """legacy/write_file.R exactly as archived (100 rows; 50 'NA' rows), used by my_refresh.R."""
    rows = [' '.join(['11'] * N_GENES + ['10'] * N_GENES)] * 50 + [' '.join(['NA'] * 2 * N_GENES)] * 50
    return '\n'.join(rows) + '\n'


# ---------------------------------------------------------------- job list
def seed_of(*key):
    return zlib.crc32('|'.join(map(str, key)).encode()) % 2000000000 + 1


def legacy_cmd(N, mu, gens, extra, seed, sel=1, freq=10, tarfit=None):
    c = [LEG, '-N', N, '-n', N_GENES, '-mutrate', mu, '-s2', 5, '-generations', gens,
         '-selection', sel, '-freq', freq, '-seed', seed, '-st_geno', 'R1R2_input.txt']
    if tarfit:
        c += ['-tarfit', tarfit]
    return c + extra


def v2_cmd(N, mu, gens, extra, seed, freq=10, tf=None):
    c = [V2, '-N', N, '-n', N_GENES, '-bits', 30, '-mu', mu, '-s', 5, '-generations', gens,
         '-freq', freq, '-seed', seed, '-out', 'v']
    if tf:
        c += ['-target_fitness', tf]
    return c + extra


def jobs(reps):
    J = []

    def add(an, arm, cond, rep, cmd, start=None, env=None, kind=None):
        J.append(dict(analysis=an, arm=arm, cond=cond, rep=rep, cmd=[str(x) for x in cmd],
                      start=start, env=env or {}, kind=kind or arm,
                      dir=os.path.join(OUT, an, arm, cond, 'rep%03d' % rep)))

    # Fig 2, Fig 3 and the distinct-GRN claim: N 100, mu 0.005, 15,000 generations
    for sel in (1, 0):
        cond = 'sel%d' % sel
        for r in range(reps['fig2']):
            s = seed_of('fig2', cond, r)
            add('fig2', 'L', cond, r, legacy_cmd(100, 0.005, 15000, ['-optimal_num', 10], s, sel=sel),
                start=start_paper(100), env={'LEGACY_OUT': 'm'}, kind='L_matrix')
            add('fig2', 'V', cond, r, v2_cmd(100, 0.005, 15000, ['-p', 0.5, '-selection', sel,
                '-init_file', 'init.txt', '-dump_freq', 10], s), start=start_paper(100), kind='V_dump')
            # review, Dec 2026: start-file sensitivity; v2 at the archived code's control-bit rate (~0.043)
            add('fig2', 'Lscript', cond, r, legacy_cmd(100, 0.005, 15000, ['-optimal_num', 10], s, sel=sel),
                start=start_script(), env={'LEGACY_OUT': 'm'}, kind='L_matrix')
            add('fig2', 'Vpc', cond, r, v2_cmd(100, 0.005, 15000, ['-p', 0.5, '-selection', sel, '-p_ctrl', PC_LEG,
                '-init_file', 'init.txt', '-dump_freq', 10], s), start=start_paper(100), kind='V_dump')
    # Fig S1: mutation rate
    for mu in (0.05, 0.1, 0.15, 0.2, 0.25):
        cond = 'mu%g' % mu
        for r in range(reps['s1']):
            s = seed_of('s1', cond, r)
            add('s1', 'L', cond, r, legacy_cmd(500, mu, 100000, ['-optimal_num', 10, '-key_genes', 10], s,
                tarfit=0.95), start=start_paper(500))
            add('s1', 'V', cond, r, v2_cmd(500, mu, 100000, ['-p', 0.5, '-init_file', 'init.txt'], s, tf=0.95),
                start=start_paper(500))
            add('s1', 'Vpc', cond, r, v2_cmd(500, mu, 100000, ['-p', 0.5, '-p_ctrl', PC_LEG, '-init_file', 'init.txt'],
                s, tf=0.95), start=start_paper(500))
    # Fig S2 and S4: recombination rate; legacy R1R2 and (broken) row swapping
    for rr in (0, 0.05, 0.1, 0.15, 0.2, 0.25):
        cond = 'rr%g' % rr
        for r in range(reps['s2']):
            s = seed_of('s2', cond, r)
            rec = ['-ploidy', 2, '-swapping', 0, '-recomb_rate', rr] if rr else []
            add('s2', 'L', cond, r, legacy_cmd(500, 0.05, 100000, ['-optimal_num', 10] + rec, s, tarfit=0.95),
                start=start_paper(500))
            if rr:
                add('s2', 'Lrow', cond, r, legacy_cmd(500, 0.05, 100000, ['-optimal_num', 10, '-ploidy', 2,
                    '-swapping', 1, '-recomb_rate', rr], s, tarfit=0.95), start=start_paper(500), kind='L')
            add('s2', 'V', cond, r, v2_cmd(500, 0.05, 100000, ['-p', 0.5, '-init_file', 'init.txt', '-recomb', rr,
                '-recomb_mode', 'crossover'], s, tf=0.95), start=start_paper(500))
    # Fig S3: optimum vector x recombination (legacy reads the target right to left)
    for opt in ('1111111111', '1111100000', '1100110011', '1010101010'):
        for rr in (0, 0.05):
            cond = 'opt%s_rr%g' % (opt, rr)
            for r in range(reps['s3']):
                s = seed_of('s3', cond, r)
                rec = ['-ploidy', 2, '-swapping', 0, '-recomb_rate', rr] if rr else []
                add('s3', 'L', cond, r, legacy_cmd(500, 0.05, 100000, ['-optimal_vec', opt] + rec, s, tarfit=0.95),
                    start=start_paper(500))
                add('s3', 'V', cond, r, v2_cmd(500, 0.05, 100000, ['-p', 0.5, '-init_file', 'init.txt',
                    '-target', opt[::-1], '-recomb', rr, '-recomb_mode', 'crossover'], s, tf=0.95),
                    start=start_paper(500))
    # Fig 5: neutrally evolving genes (5 key genes)
    for r in range(reps['fig5']):
        s = seed_of('fig5', 'k5', r)
        add('fig5', 'L', 'k5', r, legacy_cmd(500, 0.05, 100000, ['-optimal_num', 10, '-key_genes', 5], s,
            tarfit=0.95), start=start_paper(500), env={'LEGACY_OUT': 'o'}, kind='L_open')
        # sensitivity: the start file of the archived scripts (open cis, repressors)
        add('fig5', 'Lscript', 'k5', r, legacy_cmd(500, 0.05, 100000, ['-optimal_num', 10, '-key_genes', 5], s,
            tarfit=0.95), start=start_script(), env={'LEGACY_OUT': 'o'}, kind='L_open')
        add('fig5', 'V', 'k5', r, v2_cmd(500, 0.05, 100000, ['-p', 0.5, '-init_file', 'init.txt',
            '-key_genes', 5, '-extra_gens', 3000], s, tf=0.95), start=start_paper(500))
    # Fig 4: expression and topology robustness (15 probe mutations at each sample)
    for r in range(reps['fig4']):
        s = seed_of('fig4', 'rob15', r)
        add('fig4', 'L', 'rob15', r, legacy_cmd(500, 0.05, 100000, ['-optimal_num', 10, '-rob', 1,
            '-num_of_rob_mutation', 15], s, tarfit=0.95), start=start_paper(500), env={'LEGACY_OUT': 'md'},
            kind='L_rob')
        c = v2_cmd(500, 0.05, 100000, ['-p', 0.5, '-init_file', 'init.txt', '-rob', 15, '-extra_gens', 3000],
                   s, tf=0.95)
        c[0] = V2ROB
        add('fig4', 'V', 'rob15', r, c, start=start_paper(500))
        add('fig4', 'Lscript', 'rob15', r, legacy_cmd(500, 0.05, 100000, ['-optimal_num', 10, '-rob', 1,
            '-num_of_rob_mutation', 15], s, tarfit=0.95), start=start_script(), env={'LEGACY_OUT': 'md'},
            kind='L_rob')
    # Fig 6: GRN vs no GRN
    for mu in (0.05, 0.06, 0.07, 0.08, 0.09, 0.10):
        cond = 'mu%g' % mu
        for r in range(reps['fig6']):
            s = seed_of('fig6', cond, r)
            add('fig6', 'L', cond, r, [LEG, '-tarfit', 0.95, '-key_genes', 10, '-selection', 1, '-st_geno',
                'R1R2_input.txt', '-s2', 5, '-N', 500, '-ploidy', 1, '-freq', 10, '-generations', 100000,
                '-n', 10, '-mutrate', mu, '-seed', s, '-optimal_num', 10], start=start_script())
            add('fig6', 'Lsimple', cond, r, [LEG_SIMPLE, '-mu', mu, '-l', 10, '-popsize', 500, '-fm', 1,
                '-s', 5, '-p', 2, '-seed', s], kind='L_simple')
            for p in (0.5, 2):
                add('fig6', 'Vgrn_p%g' % p, cond, r, v2_cmd(500, mu, 100000, ['-p', p, '-init_file', 'init.txt'],
                    s, tf=0.95), start=start_paper(500), kind='V')
                add('fig6', 'Vdirect_p%g' % p, cond, r, v2_cmd(500, mu, 100000, ['-p', p, '-model', 'direct',
                    '-init_pheno', '0' * N_GENES], s, freq=1, tf=0.95), kind='V')
            # review, Dec 2026: load of the GRN at each mu (3000 generations past 0.95), control-bit ablation,
            # and the load threshold of the direct model at another N
            if r < 10:
                add('fig6', 'Vgrn_load', cond, r, v2_cmd(500, mu, 100000, ['-p', 0.5, '-init_file', 'init.txt',
                    '-extra_gens', 3000], s, tf=0.95), start=start_paper(500), kind='V')
            if r < 30:
                add('fig6', 'Vgrn_pc', cond, r, v2_cmd(500, mu, 100000, ['-p', 0.5, '-p_ctrl', PC_LEG,
                    '-init_file', 'init.txt'], s, tf=0.95), start=start_paper(500), kind='V')
            # review, Dec 2026: is the lower load the network or the larger genome? (a) the direct model at the
            # same mutation rate per site: 10 of the GRN's 2*10*30 = 600 sites, i.e. mu/60 (equivalent to a
            # 600-site genome with 590 neutral filler sites); (b) the share of harmful mutations of the evolved
            # GRN against a neutral-walk null of the same genotype (random genotype on its optimum plateau).
            add('fig6', 'Vdirect_site', cond, r, v2_cmd(500, mu / 60, 100000, ['-p', 0.5, '-model', 'direct',
                '-init_pheno', '0' * N_GENES, '-extra_gens', 3000], s, freq=1, tf=0.95), kind='V')
            if r < 10:
                add('fig6', 'Vgrn_neigh', cond, r, v2_cmd(500, mu, 100000, ['-p', 0.5, '-init_file', 'init.txt',
                    '-extra_gens', 3000, '-neigh', 50, '-null_walk', 20000], s, freq=250, tf=0.95),
                    start=start_paper(500), kind='V')
            if r < 20:
                add('fig6', 'Vdirect_p0.5_N2000', cond, r, v2_cmd(2000, mu, 100000, ['-p', 0.5, '-model', 'direct',
                    '-init_pheno', '0' * N_GENES], s, freq=10, tf=0.95), kind='V')
    return J


# ---------------------------------------------------------------- reduction
def read_legacy_fitness(d, freq=10):
    f = [float(x) for x in open(os.path.join(d, 'fitnesss.txt')).read().split()]
    # row k is written at generation k*freq (k = 0, 1, ...); the 2024 scripts used nrow*freq
    return dict(gen=[k * freq for k in range(len(f))], mean_fitness=f, end_gen=len(f) * freq)


def read_v2_stats(d):
    lines = open(os.path.join(d, 'v.stats.tsv')).read().splitlines()
    h = lines[0].split('\t')
    cols = {k: [] for k in ('generation', 'mean_fitness', 'frac_optimal', 'mean_open_nonkey', 'n_genotypes',
                            'rob_same_phenotype', 'rob_same_topology', 'neigh_neutral', 'neigh_worse',
                            'null_neutral', 'null_worse')}
    for ln in lines[1:]:
        v = dict(zip(h, ln.split('\t')))
        for k in cols:
            cols[k].append(float(v[k]) if v.get(k, 'NA') != 'NA' else None)
    gen = cols.pop('generation')
    return dict(gen=gen, **cols, end_gen=gen[-1])


def hubs_from_samples(samples, N):
    """samples: list of (gen, list of network keys). Distinct networks over all samples, and
    trajectories of networks that ever exceed N/2 (Fig. 3 definition)."""
    seen, maxc = set(), {}
    for g, keys in samples:
        cnt = {}
        for k in keys:
            cnt[k] = cnt.get(k, 0) + 1
        seen.update(cnt)
        for k, c in cnt.items():
            if c > maxc.get(k, 0):
                maxc[k] = c
    hub = [k for k, c in maxc.items() if c > N / 2]
    traj = {i: [] for i in range(len(hub))}
    idx = {k: i for i, k in enumerate(hub)}
    for g, keys in samples:
        cnt = {}
        for k in keys:
            if k in idx:
                cnt[idx[k]] = cnt.get(idx[k], 0) + 1
        for i in traj:
            traj[i].append(cnt.get(i, 0) / N)
    return dict(distinct_networks=len(seen), n_hubs=len(hub), hub_gen=[g for g, _ in samples],
                hub_freq=[traj[i] for i in sorted(traj)])


def W_key(r1, r2):
    out = []
    for i in range(N_GENES):
        for j in range(N_GENES):
            if r1[i] & 1:
                w = bin((r1[i] >> 1) & (r2[j] >> 1)).count('1')
                out.append(w if r2[j] & 1 else -w)
            else:
                out.append(0)
    return tuple(out)


def reduce_run(job):
    d, k = job['dir'], job['kind']
    res = {}
    if k.startswith('L') and k != 'L_simple':
        res.update(read_legacy_fitness(d))
    if k == 'L_matrix':
        N = 100
        rows = open(os.path.join(d, 'matrix.txt')).read().splitlines()
        samples = [(i * 10, [rows[i * N + j] for j in range(N)]) for i in range(len(rows) // N)]
        res.update(hubs_from_samples(samples, N))
    if k == 'L_rob':
        # gg-rob.R: per sample, fraction of individuals whose sign matrix (topology) or
        # expression vector is identical between the core population and its probe copy
        N, sign = 500, lambda row: ''.join('+' if float(x) > 0 else '-' if float(x) < 0 else '0'
                                          for x in row.split())
        topo, expr = [], []
        with open(os.path.join(d, 'matrix.txt')) as a, open(os.path.join(d, 'robustness.txt')) as b:
            while True:
                A = [a.readline() for _ in range(N)]
                B = [b.readline() for _ in range(N)]
                if not A[-1] or not B[-1]:
                    break
                topo.append(sum(sign(x) == sign(y) for x, y in zip(A, B)) / N)
        with open(os.path.join(d, 'discrete.txt')) as a, open(os.path.join(d, 'rob_discrete.txt')) as b:
            while True:
                A = [a.readline().split() for _ in range(N)]
                B = [b.readline().split() for _ in range(N)]
                if not A[-1] or not B[-1]:
                    break
                expr.append(sum(x == y for x, y in zip(A, B)) / N)
        res.update(topo_rob=topo, expr_rob=expr)
    if k == 'L_open':
        res['open_nonkey'] = [sum(map(float, l.split())) / max(1, len(l.split()))
                              for l in open(os.path.join(d, 'open_genes.txt'))]
    if k == 'L_simple':
        t = open(os.path.join(d, 'GRNgenerations.txt')).read().split()
        res['end_gen'] = float(t[0]) if t else None
    if k.startswith('V'):
        res.update(read_v2_stats(d))
    if k == 'V_dump':
        lines = open(os.path.join(d, 'v.pop.tsv')).read().splitlines()
        h = lines[0].split('\t')
        gi, r1i, r2i = h.index('generation'), h.index('R1_0'), h.index('R2_0')
        by = {}
        for ln in lines[1:]:
            v = ln.split('\t')
            r1 = [int(x) for x in v[r1i:r1i + N_GENES]]
            r2 = [int(x) for x in v[r2i:r2i + N_GENES]]
            by.setdefault(int(v[gi]), []).append(W_key(r1, r2))
        res.update(hubs_from_samples(sorted(by.items()), 100))
    for f in ('matrix.txt', 'discrete.txt', 'robustness.txt', 'rob_discrete.txt', 'v.pop.tsv', 'R1.txt', 'R2.txt', 'counts.txt', 'genotype.txt',
              'mutations.txt'):
        p = os.path.join(d, f)
        if os.path.exists(p):
            os.remove(p)
    return res


def run(job):
    d = job['dir']
    if os.path.exists(os.path.join(d, 'summary.json')):
        return 'skip'
    os.makedirs(d, exist_ok=True)
    if job['start']:
        name = 'init.txt' if job['kind'].startswith('V') else 'R1R2_input.txt'
        open(os.path.join(d, name), 'w').write(job['start'])
    env = dict(os.environ, OMP_NUM_THREADS='1', **job['env'])
    with open(os.path.join(d, 'stdout.txt'), 'w') as o:
        rc = subprocess.call(['nice', '-n', '10'] + job['cmd'], cwd=d, env=env, stdout=o, stderr=subprocess.STDOUT)
    if rc != 0:
        return 'FAIL rc=%d %s' % (rc, d)
    res = reduce_run(job)
    res.update({k: job[k] for k in ('analysis', 'arm', 'cond', 'rep', 'cmd')})
    json.dump(res, open(os.path.join(d, 'summary.json'), 'w'))
    return 'ok'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--only', default='fig2,fig4,s1,s2,s3,fig5,fig6')
    ap.add_argument('--arms', default='', help='comma list of arms to run (default all)')
    ap.add_argument('--jobs', type=int, default=4)
    ap.add_argument('--reps', default='fig2=20,fig4=30,s1=30,s2=30,s3=30,fig5=30,fig6=100')
    ap.add_argument('--list', action='store_true')
    a = ap.parse_args()
    reps = dict(fig2=20, fig4=30, s1=30, s2=30, s3=30, fig5=30, fig6=100)
    reps.update({k: int(v) for k, v in (x.split('=') for x in a.reps.split(','))})
    only, arms = set(a.only.split(',')), set(filter(None, a.arms.split(',')))
    J = [j for j in jobs(reps) if j['analysis'] in only and (not arms or j['arm'] in arms)]
    if a.list:
        from collections import Counter
        for (an, arm), n in sorted(Counter((j['analysis'], j['arm']) for j in J).items()):
            print(an, arm, n)
        print('total', len(J))
        return
    build_legacy()
    # slow legacy jobs first so the pool stays busy to the end
    J.sort(key=lambda j: (not j['arm'].startswith('L'), j['analysis']))
    fails = 0
    with ThreadPoolExecutor(a.jobs) as ex:
        for i, f in enumerate(as_completed([ex.submit(run, j) for j in J])):
            r = f.result()
            if r.startswith('FAIL'):
                fails += 1
                print(r, flush=True)
            if (i + 1) % 50 == 0:
                print('%d/%d done, %d failed' % (i + 1, len(J), fails), flush=True)
    print('finished: %d jobs, %d failed' % (len(J), fails))


if __name__ == '__main__':
    main()
