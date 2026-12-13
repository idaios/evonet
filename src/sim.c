#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <gsl/gsl_rng.h>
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
    if (!parents) return;
    double a[4] = {0}, r[4] = {0}, ratio = 0.0;   /* sx, sy, sxx, sxy */
    long na = 0, nr = 0, nratio = 0;
    for (int i = 0; i < pop->N; ++i) {
        const indiv *c = &pop->ind[i];
        if (c->parent1 < 0) continue;
        double x = parents->ind[c->parent1].fitness;
        if (c->parent2 >= 0)
            x = 0.5 * (x + parents->ind[c->parent2].fitness);
        double y = c->fitness;
        a[0] += x; a[1] += y; a[2] += x * x; a[3] += x * y; ++na;
        if (c->parent2 >= 0) {
            r[0] += x; r[1] += y; r[2] += x * x; r[3] += x * y; ++nr;
            if (x > 0) { ratio += y / x; ++nratio; }
        }
    }
    if (na == 0) return;
    st->frac_recomb = (double)nr / na;
    st->po_slope = slope(a[0], a[1], a[2], a[3], na);
    st->po_slope_recomb = slope(r[0], r[1], r[2], r[3], nr);
    st->recomb_fit_ratio = nratio ? ratio / nratio : NAN;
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
    if (P->rob_mutations > 0 && rob_rng) {
        /* Mutational robustness: every individual receives exactly
         * rob_mutations mutations (separate RNG stream, so probing does not
         * alter the evolutionary trajectory) and is re-developed. */
        int same = 0, n_ratio = 0;
        double ratio = 0.0;
        for (int i = 0; i < pop->N; ++i) {
            indiv m = pop->ind[i];
            mutate(&m, P, rob_rng, P->rob_mutations);
            evaluate(&m, P, lut);
            if (m.pheno == pop->ind[i].pheno && m.period == pop->ind[i].period) ++same;
            if (pop->ind[i].fitness > 0.0) {   /* fitness can underflow to 0 for tiny s */
                ratio += m.fitness / pop->ind[i].fitness;
                ++n_ratio;
            }
        }
        st->rob_same_pheno = (double)same / pop->N;
        st->rob_mean_fit_ratio = n_ratio ? ratio / n_ratio : NAN;
    }

    st->neigh_better = st->neigh_neutral = st->neigh_worse = NAN;
    if (P->neigh_sample > 0 && neigh_rng) {
        /* all individuals if the sample is at least N, otherwise a random
         * sample with replacement (separate RNG stream) */
        int k = P->neigh_sample >= pop->N ? pop->N : P->neigh_sample;
        double b = 0, nt = 0, w = 0;
        for (int j = 0; j < k; ++j) {
            int i = (k == pop->N) ? j : (int)gsl_rng_uniform_int(neigh_rng, pop->N);
            double bb, nn, ww;
            neighbourhood(&pop->ind[i], P, lut, &bb, &nn, &ww);
            b += bb; nt += nn; w += ww;
        }
        st->neigh_better = b / k;
        st->neigh_neutral = nt / k;
        st->neigh_worse = w / k;
    }

    parent_offspring(pop, parents, st);
}

static void write_stats_header(FILE *f)
{
    fprintf(f, "generation\tN\tselection\tmean_fitness\tsd_fitness\tmax_fitness\tfrac_optimal\t"
               "mean_distance\tn_genotypes\tfrac_cyclic\tmean_open_nonkey\t"
               "rob_same_phenotype\trob_fitness_ratio\tneigh_better\tneigh_neutral\tneigh_worse\t"
               "frac_recombinant\tpo_slope\tpo_slope_recombinant\trecomb_fitness_ratio\n");
}

static void write_stats(FILE *f, const gen_stats *st, int selection)
{
    fprintf(f, "%ld\t%d\t%d\t%.6f\t%.6f\t%.6f\t%.6f\t%.4f\t%d\t%.6f\t%.4f\t",
            st->gen, st->N, selection, st->mean_fit, st->sd_fit, st->max_fit, st->frac_opt,
            st->mean_dist, st->n_genotypes, st->frac_cyclic, st->mean_open_nonkey);
    double rest[] = {st->rob_same_pheno, st->rob_mean_fit_ratio, st->neigh_better, st->neigh_neutral,
                     st->neigh_worse, st->frac_recomb, st->po_slope, st->po_slope_recomb,
                     st->recomb_fit_ratio};
    int nrest = (int)(sizeof rest / sizeof rest[0]);
    for (int i = 0; i < nrest; ++i) {
        if (isnan(rest[i])) fprintf(f, "NA");
        else fprintf(f, "%.6f", rest[i]);
        fputc(i == nrest - 1 ? '\n' : '\t', f);
    }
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

long run_simulation(const params *P, FILE *stats_out, FILE *pop_out, char *err, size_t errlen)
{
    gsl_rng *r = gsl_rng_alloc(gsl_rng_mt19937);
    gsl_rng *rob = gsl_rng_alloc(gsl_rng_mt19937);
    gsl_rng *neigh = gsl_rng_alloc(gsl_rng_mt19937);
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

    population *cur = &a, *nxt = &b;
    gen_stats st;
    int next_event = 0;
    long stop_at = -1;
    long gen = 0;
    int selection = P->selection;

    if (stats_out) write_stats_header(stats_out);
    if (pop_out) write_pop_header(pop_out, P);

    for (;;) {
        int last_line = 0;
        double mf = mean_fitness(cur);
        if (P->target_fitness >= 0 && stop_at < 0 && mf >= P->target_fitness)
            stop_at = gen + P->extra_gens;
        if (gen >= P->generations || (stop_at >= 0 && gen >= stop_at))
            last_line = 1;

        if (stats_out && (gen % P->freq == 0 || last_line)) {
            compute_stats(cur, gen > 0 ? nxt : NULL, P, gen, rob, neigh, lut, &st);
            write_stats(stats_out, &st, selection);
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
        nxt->N = cur->N;
        while (next_event < P->n_events && P->events[next_event].generation == gen)
            nxt->N = P->events[next_event++].size;

        reproduce(cur, nxt, P, selection, r, lut, cum);
        population *tmp = cur; cur = nxt; nxt = tmp;
    }
    last = gen;

done:
    free(a.ind);
    free(b.ind);
    free(cum);
    gsl_rng_free(r);
    gsl_rng_free(rob);
    gsl_rng_free(neigh);
    return last;
}
