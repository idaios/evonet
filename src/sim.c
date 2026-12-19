#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include "evonet.h"

/* Least-squares slope of y on x; NaN if x has no variance. */
static double slope(double sx, double sy, double sxx, double sxy, long n)
{
    if (n < 2) return NAN;
    double vx = sxx / n - (sx / n) * (sx / n);
    if (!(vx > 1e-15)) return NAN;
    return (sxy / n - (sx / n) * (sy / n)) / vx;
}

static void parent_offspring(const population *pop, const population *parents, gen_stats *st)
{
    st->frac_recomb = st->po_slope = st->po_slope_recomb = st->recomb_fit_ratio = NAN;
    st->po_slope_clonal = st->sel_diff = st->trans_loss = NAN;
    if (!parents) return;
    double a[4] = {0}, r[4] = {0}, c[4] = {0}, ratio = 0.0;   /* sx, sy, sxx, sxy */
    long na = 0, nr = 0, nc = 0, nratio = 0;
    for (int i = 0; i < pop->N; ++i) {
        const indiv *ch = &pop->ind[i];
        if (ch->parent1 < 0) continue;
        double x = parents->ind[ch->parent1].fitness;
        if (ch->parent2 >= 0)
            x = 0.5 * (x + parents->ind[ch->parent2].fitness);
        double y = ch->fitness;
        a[0] += x; a[1] += y; a[2] += x * x; a[3] += x * y; ++na;
        if (ch->parent2 >= 0) {
            r[0] += x; r[1] += y; r[2] += x * x; r[3] += x * y; ++nr;
            if (x > 0) { ratio += y / x; ++nratio; }
        } else {
            c[0] += x; c[1] += y; c[2] += x * x; c[3] += x * y; ++nc;
        }
    }
    if (na == 0) return;
    st->frac_recomb = (double)nr / na;
    st->po_slope = slope(a[0], a[1], a[2], a[3], na);
    st->po_slope_recomb = slope(r[0], r[1], r[2], r[3], nr);
    st->po_slope_clonal = slope(c[0], c[1], c[2], c[3], nc);
    st->recomb_fit_ratio = nratio ? ratio / nratio : NAN;

    /* Result 2a (theory/theory.md): mean offspring fitness = a + b (m + V/m),
     * with m, V the mean and variance of fitness in the parent generation.
     * sel_diff = V/m; trans_loss = m - (a + b m). */
    double m = 0.0, v = 0.0;
    for (int i = 0; i < parents->N; ++i) m += parents->ind[i].fitness;
    m /= parents->N;
    for (int i = 0; i < parents->N; ++i) {
        double d = parents->ind[i].fitness - m;
        v += d * d;
    }
    v /= parents->N;
    if (m > 0) st->sel_diff = v / m;
    if (!isnan(st->po_slope)) {
        double b = st->po_slope;
        double icpt = a[1] / na - b * a[0] / na;
        st->trans_loss = m - (icpt + b * m);
    }
}

void compute_stats(const population *pop, const population *parents, const params *P, long gen,
                   gsl_rng *rob_rng, gsl_rng *neigh_rng, const double *lut, gen_stats *st)
{
    uint32_t nmask = region_mask(P->n);
    uint32_t kmask = region_mask(P->key_genes);
    double sum = 0.0, sumsq = 0.0, mx = -1.0, dsum = 0.0, open = 0.0;
    int opt = 0, cyc = 0;

    for (int i = 0; i < pop->N; ++i) {
        const indiv *x = &pop->ind[i];
        sum += x->fitness;
        sumsq += x->fitness * x->fitness;
        if (x->fitness > mx) mx = x->fitness;
        dsum += x->dist;
        if (x->dist == 0) ++opt;
        if (x->period > 1) ++cyc;
        open += __builtin_popcount(x->pheno & nmask & ~kmask);
    }
    st->gen = gen;
    st->N = pop->N;
    st->mean_fit = sum / pop->N;
    double var = sumsq / pop->N - st->mean_fit * st->mean_fit;
    st->sd_fit = var > 0 ? sqrt(var) : 0.0;
    st->max_fit = mx;
    st->frac_opt = (double)opt / pop->N;
    st->mean_dist = dsum / pop->N;
    st->n_genotypes = count_genotypes(pop, P);
    st->frac_cyclic = (double)cyc / pop->N;
    st->mean_open_nonkey = open / pop->N;

    st->rob_same_pheno = NAN;
    st->rob_mean_fit_ratio = NAN;
    st->rob_same_topology = NAN;
    if (P->rob_mutations > 0 && rob_rng) {
        /* Mutational robustness: every individual receives exactly
         * rob_mutations mutations (separate RNG stream, so probing does not
         * alter the evolutionary trajectory) and is re-developed. */
        int same = 0, same_topo = 0, n_ratio = 0;
        double ratio = 0.0;
        for (int i = 0; i < pop->N; ++i) {
            indiv m = pop->ind[i];
            mutate(&m, P, rob_rng, P->rob_mutations);
            evaluate(&m, P, lut);
            if (m.pheno == pop->ind[i].pheno && m.period == pop->ind[i].period) ++same;
            /* topology robustness (EvoNET 2024, Fig. 4): every interaction keeps its sign */
            int topo = 1;
            for (int a = 0; a < P->n && topo; ++a)
                for (int b = 0; b < P->n; ++b) {
                    int w0 = interaction(pop->ind[i].r1[a], pop->ind[i].r2[b]);
                    int w1 = interaction(m.r1[a], m.r2[b]);
                    if ((w0 > 0) - (w0 < 0) != (w1 > 0) - (w1 < 0)) { topo = 0; break; }
                }
            same_topo += topo;
            if (pop->ind[i].fitness > 0.0) {   /* fitness can underflow to 0 for tiny s */
                ratio += m.fitness / pop->ind[i].fitness;
                ++n_ratio;
            }
        }
        st->rob_same_pheno = (double)same / pop->N;
        st->rob_same_topology = (double)same_topo / pop->N;
        st->rob_mean_fit_ratio = n_ratio ? ratio / n_ratio : NAN;
    }

    st->neigh_better = st->neigh_neutral = st->neigh_worse = st->neigh_mean_fit = NAN;
    st->null_better = st->null_neutral = st->null_worse = st->null_mean_fit = NAN;
    st->neigh2_better = st->neigh2_staged = st->null2_better = st->null2_staged = NAN;
    if (P->neigh_sample > 0 && neigh_rng) {
        /* all individuals if the sample is at least N, otherwise a random
         * sample with replacement (separate RNG stream). With -null_walk,
         * each sampled genotype is also moved by a neutral walk and the
         * neighbourhood of the end point is scored: the null expectation
         * for a genotype of the same fitness. */
        int k = P->neigh_sample >= pop->N ? pop->N : P->neigh_sample;
        double b = 0, nt = 0, w = 0, mf = 0;
        double zb = 0, zn = 0, zw = 0, zf = 0;
        double b2 = 0, s2 = 0, zb2 = 0, zs2 = 0;
        for (int j = 0; j < k; ++j) {
            int i = (k == pop->N) ? j : (int)gsl_rng_uniform_int(neigh_rng, pop->N);
            double bb, nn, ww, ff;
            neighbourhood(&pop->ind[i], P, lut, &bb, &nn, &ww, &ff);
            b += bb; nt += nn; w += ww; mf += ff;
            if (P->neigh2 > 0) {
                neighbourhood2(&pop->ind[i], P, lut, P->neigh2, neigh_rng, &bb, &nn);
                b2 += bb; s2 += nn;
            }
            if (P->null_walk > 0) {
                indiv y = pop->ind[i];
                neutral_walk(&y, P, lut, P->null_walk, neigh_rng);
                neighbourhood(&y, P, lut, &bb, &nn, &ww, &ff);
                zb += bb; zn += nn; zw += ww; zf += ff;
                if (P->neigh2 > 0) {
                    neighbourhood2(&y, P, lut, P->neigh2, neigh_rng, &bb, &nn);
                    zb2 += bb; zs2 += nn;
                }
            }
        }
        st->neigh_better = b / k;
        st->neigh_neutral = nt / k;
        st->neigh_worse = w / k;
        st->neigh_mean_fit = mf / k;
        if (P->neigh2 > 0) {
            st->neigh2_better = b2 / k;
            st->neigh2_staged = s2 / k;
            if (P->null_walk > 0) {
                st->null2_better = zb2 / k;
                st->null2_staged = zs2 / k;
            }
        }
        if (P->null_walk > 0) {
            st->null_better = zb / k;
            st->null_neutral = zn / k;
            st->null_worse = zw / k;
            st->null_mean_fit = zf / k;
        }
    }

    st->adj_ratio = NAN;
    if (P->model == MODEL_GRN) {
        double sr = 0.0;
        int nr = 0;
        for (int i = 0; i < pop->N; ++i) {
            double a = adjacency_ratio(&pop->ind[i], P->n);
            if (!isnan(a)) { sr += a; ++nr; }
        }
        if (nr) st->adj_ratio = sr / nr;
    }
    st->target = P->target;
    st->lin_cor = st->lin_slope = st->lin_frac = NAN;

    parent_offspring(pop, parents, st);
}

static void write_stats_header(FILE *f)
{
    fprintf(f, "generation\tN\tselection\tmean_fitness\tsd_fitness\tmax_fitness\tfrac_optimal\t"
               "mean_distance\tn_genotypes\tfrac_cyclic\tmean_open_nonkey\t"
               "rob_same_phenotype\trob_fitness_ratio\tneigh_better\tneigh_neutral\tneigh_worse\t"
               "frac_recombinant\tpo_slope\tpo_slope_recombinant\trecomb_fitness_ratio\t"
               "neigh_mean_fitness\tnull_better\tnull_neutral\tnull_worse\tnull_mean_fitness\t"
               "lineage_cor\tlineage_slope\tlineage_frac\tadj_ratio\tpo_slope_clonal\tsel_diff\t"
               "trans_loss\tneigh2_better\tneigh2_staged\tnull2_better\tnull2_staged\trob_same_topology\ttarget\n");
}

static void bits_to_string(uint32_t v, int n, char *buf);

static void write_stats(FILE *f, const gen_stats *st, int selection, int n)
{
    fprintf(f, "%ld\t%d\t%d\t%.6f\t%.6f\t%.6f\t%.6f\t%.4f\t%d\t%.6f\t%.4f\t",
            st->gen, st->N, selection, st->mean_fit, st->sd_fit, st->max_fit, st->frac_opt,
            st->mean_dist, st->n_genotypes, st->frac_cyclic, st->mean_open_nonkey);
    double rest[] = {st->rob_same_pheno, st->rob_mean_fit_ratio, st->neigh_better, st->neigh_neutral,
                     st->neigh_worse, st->frac_recomb, st->po_slope, st->po_slope_recomb,
                     st->recomb_fit_ratio, st->neigh_mean_fit, st->null_better, st->null_neutral,
                     st->null_worse, st->null_mean_fit, st->lin_cor, st->lin_slope, st->lin_frac,
                     st->adj_ratio, st->po_slope_clonal, st->sel_diff, st->trans_loss,
                     st->neigh2_better, st->neigh2_staged, st->null2_better, st->null2_staged,
                     st->rob_same_topology};
    int nrest = (int)(sizeof rest / sizeof rest[0]);
    for (int i = 0; i < nrest; ++i) {
        if (isnan(rest[i])) fprintf(f, "NA");
        else fprintf(f, "%.6f", rest[i]);
        fputc('\t', f);
    }
    char buf[MAX_GENES + 1];
    bits_to_string(st->target, n, buf);
    fprintf(f, "%s\n", buf);
}

int pedigree_init(pedigree *pd, int K, int cap, int keep_genotypes)
{
    memset(pd, 0, sizeof *pd);
    pd->K = K;
    pd->cap = cap;
    size_t slots = (size_t)(K + 1);
    pd->N = calloc(slots, sizeof(int));
    pd->p1 = malloc(slots * cap * sizeof(int));
    pd->p2 = malloc(slots * cap * sizeof(int));
    pd->fit = malloc(slots * cap * sizeof(double));
    pd->c = malloc((size_t)cap * sizeof(double));
    pd->c2 = malloc((size_t)cap * sizeof(double));
    if (keep_genotypes) pd->ind = malloc(slots * cap * sizeof(indiv));
    if ((keep_genotypes && !pd->ind) || !pd->N || !pd->p1 || !pd->p2 || !pd->fit || !pd->c || !pd->c2) {
        pedigree_free(pd);
        return -1;
    }
    return 0;
}

void pedigree_free(pedigree *pd)
{
    free(pd->N); free(pd->p1); free(pd->p2); free(pd->fit); free(pd->c); free(pd->c2); free(pd->ind);
    memset(pd, 0, sizeof *pd);
}

static void pedigree_store(pedigree *pd, const population *pop, int slot)
{
    pd->N[slot] = pop->N;
    size_t off = (size_t)slot * pd->cap;
    for (int i = 0; i < pop->N; ++i) {
        pd->p1[off + i] = pop->ind[i].parent1;
        pd->p2[off + i] = pop->ind[i].parent2;
        pd->fit[off + i] = pop->ind[i].fitness;
    }
    if (pd->ind) memcpy(pd->ind + off, pop->ind, (size_t)pop->N * sizeof(indiv));
}

void pedigree_record(pedigree *pd, const population *pop)
{
    pedigree_store(pd, pop, (int)(pd->filled % (pd->K + 1)));
    pd->filled++;
}

/* After an environmental shift the latest generation is re-evaluated: its
 * recorded fitness must be the one selection acts on. */
static void pedigree_refit(pedigree *pd, const population *pop)
{
    if (pd->filled > 0)
        pedigree_store(pd, pop, (int)((pd->filled - 1) % (pd->K + 1)));
}

const double *pedigree_contributions(pedigree *pd, int back, int lag)
{
    int S = pd->K + 1;
    if (lag < 0 || lag > back || back > pd->K || pd->filled <= back) return NULL;
    int s = (int)((pd->filled - 1 - (back - lag)) % S);
    for (int i = 0; i < pd->N[s]; ++i) pd->c[i] = 1.0;
    for (int step = 0; step < lag; ++step) {
        int prev = (s - 1 + S) % S;
        size_t off = (size_t)s * pd->cap;
        for (int i = 0; i < pd->N[prev]; ++i) pd->c2[i] = 0.0;
        for (int i = 0; i < pd->N[s]; ++i) {
            int a = pd->p1[off + i], b = pd->p2[off + i];
            if (a < 0) continue;
            if (b >= 0) { pd->c2[a] += 0.5 * pd->c[i]; pd->c2[b] += 0.5 * pd->c[i]; }
            else pd->c2[a] += pd->c[i];
        }
        double *t = pd->c; pd->c = pd->c2; pd->c2 = t;
        s = prev;
    }
    return pd->c;
}

void pedigree_stats(pedigree *pd, gen_stats *st)
{
    st->lin_cor = st->lin_slope = st->lin_frac = NAN;
    if (!pedigree_contributions(pd, pd->K, pd->K)) return;
    int s = (int)((pd->filled - 1 - pd->K) % (pd->K + 1));
    /* s is the generation K back; c holds its contributions */
    int n = pd->N[s];
    const double *f = pd->fit + (size_t)s * pd->cap;
    double sf = 0, sc = 0, sff = 0, scc = 0, sfc = 0;
    int alive = 0;
    for (int i = 0; i < n; ++i) {
        sf += f[i]; sc += pd->c[i];
        sff += f[i] * f[i]; scc += pd->c[i] * pd->c[i]; sfc += f[i] * pd->c[i];
        if (pd->c[i] > 0) ++alive;
    }
    st->lin_frac = (double)alive / n;
    double mf = sf / n, mc = sc / n;
    double vf = sff / n - mf * mf, vc = scc / n - mc * mc, cov = sfc / n - mf * mc;
    if (vf > 1e-15 && vc > 1e-15)
        st->lin_cor = cov / sqrt(vf * vc);
    if (vf > 1e-15 && mf > 0 && mc > 0)
        st->lin_slope = (cov / (mf * mc)) / (vf / (mf * mf));   /* relative c on relative f */
}

void count_transitions(trans_counts *tc, const population *children, const population *parents)
{
    for (int i = 0; i < parents->N; ++i)
        ++tc->occupancy[parents->ind[i].dist];
    for (int i = 0; i < children->N; ++i) {
        const indiv *c = &children->ind[i];
        int a = parents->ind[c->parent1].dist;
        if (c->parent2 >= 0) {
            ++tc->recomb[a][c->dist];
            ++tc->recomb[parents->ind[c->parent2].dist][c->dist];
        } else {
            ++tc->clonal[a][c->dist];
        }
    }
    ++tc->generations;
}

static void write_transitions(FILE *f, const trans_counts *tc, const params *P, const double *lut)
{
    fprintf(f, "kind\tparent_distance\tparent_fitness\tcount");
    for (int b = 0; b <= P->key_genes; ++b) fprintf(f, "\td%d", b);
    fputc('\n', f);
    for (int kind = 0; kind < 3; ++kind)
        for (int a = 0; a <= P->key_genes; ++a) {
            const long long *row = kind == 0 ? tc->clonal[a] : tc->recomb[a];
            long long n = 0;
            if (kind == 2) n = tc->occupancy[a];
            else for (int b = 0; b <= P->key_genes; ++b) n += row[b];
            fprintf(f, "%s\t%d\t%.10g\t%lld", kind == 0 ? "clonal" : kind == 1 ? "recombinant" : "occupancy",
                    a, lut[a], n);
            for (int b = 0; b <= P->key_genes; ++b) {
                if (kind == 2) fprintf(f, "\tNA");
                else fprintf(f, "\t%lld", row[b]);
            }
            fputc('\n', f);
        }
}

double offspring_distribution(const indiv *parents, const double *cum, int N, int i, int M,
                              const params *P, const double *lut, gsl_rng *r, double *hist)
{
    double sum = 0.0;
    for (int d = 0; d <= P->key_genes; ++d) hist[d] = 0.0;
    for (int m = 0; m < M; ++m) {
        indiv ch = parents[i];
        if (P->recomb > 0.0 && gsl_rng_uniform(r) < P->recomb) {
            int j = pick_weighted(cum, N, gsl_rng_uniform(r) * cum[N - 1]);
            /* first or second parent with equal probability */
            if (gsl_rng_uniform(r) < 0.5) recombine(&ch, &parents[i], &parents[j], P, r);
            else                          recombine(&ch, &parents[j], &parents[i], P, r);
        }
        mutate(&ch, P, r, (int)gsl_ran_poisson(r, P->mu));
        evaluate(&ch, P, lut);
        sum += ch.fitness;
        hist[ch.dist] += 1.0 / M;
    }
    return sum / M;
}

/* Lags 1, 2, 5, 10, 20, 50, ... below K, then K itself. */
static int lineage_lags(int K, int *lags)
{
    static const int step[] = {1, 2, 5};
    int n = 0;
    for (long dec = 1; dec < K; dec *= 10)
        for (int j = 0; j < 3; ++j)
            if (step[j] * dec < K) lags[n++] = (int)(step[j] * dec);
    lags[n++] = K;
    return n;
}

static void write_lineage_header(FILE *f, const params *P)
{
    int lags[32], nl = lineage_lags(P->lineage, lags);
    fprintf(f, "cohort\tindividual\tparent1\tparent2\tdistance\tfitness\tneigh_mean_fitness\tp_better\tp_neutral\tp_worse\t"
               "offspring_mean_fitness");
    for (int d = 0; d <= P->key_genes; ++d) fprintf(f, "\toff_d%d", d);
    for (int l = 0; l < nl; ++l) fprintf(f, "\tc%d", lags[l]);
    fputc('\n', f);
}

/* One line per individual of the generation K back. Returns -1 if out of memory. */
static int write_lineage(FILE *f, pedigree *pd, const params *P, long gen, const double *lut, gsl_rng *r)
{
    int lags[32], nl = lineage_lags(P->lineage, lags);
    if (pd->filled <= pd->K) return 0;
    int s = (int)((pd->filled - 1 - pd->K) % (pd->K + 1));
    int n = pd->N[s];
    const indiv *x = pd->ind + (size_t)s * pd->cap;
    double *cum = malloc((size_t)n * sizeof(double));
    double *c = malloc((size_t)nl * n * sizeof(double));
    if (!cum || !c) { free(cum); free(c); return -1; }
    double tot = 0.0;
    for (int i = 0; i < n; ++i) cum[i] = (tot += x[i].fitness);
    for (int l = 0; l < nl; ++l)
        memcpy(c + (size_t)l * n, pedigree_contributions(pd, pd->K, lags[l]), (size_t)n * sizeof(double));
    for (int i = 0; i < n; ++i) {
        double b, nt, w, q, h[MAX_GENES + 1];
        neighbourhood(&x[i], P, lut, &b, &nt, &w, &q);
        double m = offspring_distribution(x, cum, n, i, P->lineage_out, P, lut, r, h);
        fprintf(f, "%ld\t%d\t%d\t%d\t%d\t%.8g\t%.8g\t%.6g\t%.6g\t%.6g\t%.8g", gen - pd->K, i, x[i].parent1, x[i].parent2, x[i].dist,
                x[i].fitness, q, b, nt, w, m);
        for (int d = 0; d <= P->key_genes; ++d) fprintf(f, "\t%.6g", h[d]);
        for (int l = 0; l < nl; ++l) fprintf(f, "\t%.8g", c[(size_t)l * n + i]);
        fputc('\n', f);
    }
    free(cum); free(c);
    return 0;
}

static void bits_to_string(uint32_t v, int n, char *buf)
{
    for (int i = 0; i < n; ++i)
        buf[i] = (v >> i) & 1u ? '1' : '0';   /* gene 0 first */
    buf[n] = '\0';
}

static void write_pop_header(FILE *f, const params *P)
{
    fprintf(f, "generation\tindividual\tparent1\tparent2\tn_mutations");
    if (P->model == MODEL_GRN) {
        for (int i = 0; i < P->n; ++i) fprintf(f, "\tR1_%d", i);
        for (int i = 0; i < P->n; ++i) fprintf(f, "\tR2_%d", i);
    }
    fprintf(f, "\tphenotype\tperiod\tdistance\tfitness\n");
}

static void write_pop(FILE *f, const population *pop, const params *P, long gen)
{
    char buf[MAX_GENES + 1];
    for (int k = 0; k < pop->N; ++k) {
        const indiv *x = &pop->ind[k];
        fprintf(f, "%ld\t%d\t%d\t%d\t%d", gen, k, x->parent1, x->parent2, x->n_mut);
        if (P->model == MODEL_GRN) {
            for (int i = 0; i < P->n; ++i) fprintf(f, "\t%u", x->r1[i]);
            for (int i = 0; i < P->n; ++i) fprintf(f, "\t%u", x->r2[i]);
        }
        bits_to_string(x->pheno, P->n, buf);
        fprintf(f, "\t%s\t%d\t%d\t%.6g\n", buf, x->period, x->dist, x->fitness);
    }
}

static double mean_fitness(const population *pop)
{
    double s = 0.0;
    for (int i = 0; i < pop->N; ++i) s += pop->ind[i].fitness;
    return s / pop->N;
}

static int max_population_size(const params *P)
{
    int m = P->N;
    for (int e = 0; e < P->n_events; ++e)
        if (P->events[e].size > m) m = P->events[e].size;
    return m;
}

long run_simulation(const params *P0, const outputs *out, char *err, size_t errlen)
{
    FILE *stats_out = out->stats, *pop_out = out->pop;
    trans_counts tc;
    memset(&tc, 0, sizeof tc);
    params Q = *P0;            /* the target changes in a changing environment */
    const params *P = &Q;
    gsl_rng *r = gsl_rng_alloc(gsl_rng_mt19937);
    gsl_rng *env = gsl_rng_alloc(gsl_rng_mt19937);
    gsl_rng_set(env, P->seed ^ 0x165667B19E3779F9ul);
    pedigree pd = {0};
    gsl_rng *rob = gsl_rng_alloc(gsl_rng_mt19937);
    gsl_rng *neigh = gsl_rng_alloc(gsl_rng_mt19937);
    gsl_rng *lin = gsl_rng_alloc(gsl_rng_mt19937);   /* simulated offspring of ancestors */
    gsl_rng_set(lin, P->seed ^ 0x27D4EB2F165667C5ul);
    gsl_rng_set(r, P->seed);
    gsl_rng_set(rob, P->seed ^ 0x9E3779B97F4A7C15ul);
    gsl_rng_set(neigh, P->seed ^ 0xC2B2AE3D27D4EB4Ful);

    double lut[MAX_GENES + 1];
    fitness_table(P, lut);

    int cap = max_population_size(P);
    population a = {0, NULL}, b = {0, NULL};
    double *cum = malloc((size_t)cap * sizeof(double));
    long last = -1;

    if (!cum || init_population(&a, P, r, err, errlen) != 0)
        goto done;
    /* both buffers get the largest size any event will need */
    a.ind = realloc(a.ind, (size_t)cap * sizeof(indiv));
    b.ind = calloc((size_t)cap, sizeof(indiv));
    if (!a.ind || !b.ind) {
        snprintf(err, errlen, "out of memory");
        goto done;
    }
    for (int i = 0; i < a.N; ++i)
        evaluate(&a.ind[i], P, lut);
    if (P->lineage > 0) {
        if (pedigree_init(&pd, P->lineage, cap, P->lineage_out > 0) != 0) {
            snprintf(err, errlen, "out of memory (pedigree)");
            goto done;
        }
        pedigree_record(&pd, &a);
    }

    population *cur = &a, *nxt = &b;
    gen_stats st;
    int next_event = 0;
    long stop_at = -1;
    long gen = 0;
    int selection = P->selection;

    if (stats_out) write_stats_header(stats_out);
    if (pop_out) write_pop_header(pop_out, P);
    if (out->lineage && P->lineage_out > 0) write_lineage_header(out->lineage, P);

    for (;;) {
        int last_line = 0;
        double mf = mean_fitness(cur);
        if (P->target_fitness >= 0 && stop_at < 0 && mf >= P->target_fitness)
            stop_at = gen + P->extra_gens;
        if (gen >= P->generations || (stop_at >= 0 && gen >= stop_at))
            last_line = 1;

        if (stats_out && (gen % P->freq == 0 || last_line)) {
            compute_stats(cur, gen > 0 ? nxt : NULL, P, gen, rob, neigh, lut, &st);
            if (P->lineage > 0) pedigree_stats(&pd, &st);
            write_stats(stats_out, &st, selection, P->n);
        }
        if (out->lineage && P->lineage_out > 0 && (gen % P->freq == 0 || last_line) &&
            write_lineage(out->lineage, &pd, P, gen, lut, lin) != 0) {
            snprintf(err, errlen, "out of memory (lineage table)");
            goto done;
        }
        if (pop_out && P->dump_freq > 0 && (gen % P->dump_freq == 0 || last_line))
            write_pop(pop_out, cur, P, gen);
        if (P->verbose && gen % P->freq == 0)
            fprintf(stderr, "generation %ld  mean fitness %.6f\n", gen, mf);
        if (last_line)
            break;

        ++gen;
        if (P->switch_gen >= 0 && gen == P->switch_gen)
            selection = !selection;
        if (P->shift_every > 0 && gen >= P->shift_start &&
            (gen - P->shift_start) % P->shift_every == 0) {
            /* the environment changes before this generation's parents are
             * chosen: they are judged against the new optimum */
            shift_target(&Q, P->shift_genes, env);
            for (int i = 0; i < cur->N; ++i)
                evaluate(&cur->ind[i], P, lut);
            if (P->lineage > 0) pedigree_refit(&pd, cur);
        }
        nxt->N = cur->N;
        while (next_event < P->n_events && P->events[next_event].generation == gen)
            nxt->N = P->events[next_event++].size;

        reproduce(cur, nxt, P, selection, r, lut, cum);
        if (P->trans_from >= 0 && gen >= P->trans_from) count_transitions(&tc, nxt, cur);
        population *tmp = cur; cur = nxt; nxt = tmp;
        if (P->lineage > 0) pedigree_record(&pd, cur);
    }
    if (out->trans && P->trans_from >= 0) write_transitions(out->trans, &tc, P, lut);
    last = gen;

done:
    free(a.ind);
    free(b.ind);
    free(cum);
    gsl_rng_free(r);
    gsl_rng_free(rob);
    gsl_rng_free(neigh);
    gsl_rng_free(env);
    gsl_rng_free(lin);
    pedigree_free(&pd);
    return last;
}
