#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <gsl/gsl_rng.h>
#include "evonet.h"

void compute_stats(const population *pop, const params *P, long gen, gsl_rng *rob_rng,
                   const double *lut, gen_stats *st)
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
}

static void write_stats_header(FILE *f)
{
    fprintf(f, "generation\tN\tselection\tmean_fitness\tsd_fitness\tmax_fitness\tfrac_optimal\t"
               "mean_distance\tn_genotypes\tfrac_cyclic\tmean_open_nonkey\t"
               "rob_same_phenotype\trob_fitness_ratio\n");
}

static void write_stats(FILE *f, const gen_stats *st, int selection)
{
    fprintf(f, "%ld\t%d\t%d\t%.6f\t%.6f\t%.6f\t%.6f\t%.4f\t%d\t%.6f\t%.4f\t",
            st->gen, st->N, selection, st->mean_fit, st->sd_fit, st->max_fit, st->frac_opt,
            st->mean_dist, st->n_genotypes, st->frac_cyclic, st->mean_open_nonkey);
    if (isnan(st->rob_same_pheno)) fprintf(f, "NA\tNA\n");
    else fprintf(f, "%.6f\t%.6f\n", st->rob_same_pheno, st->rob_mean_fit_ratio);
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
    gsl_rng_set(r, P->seed);
    gsl_rng_set(rob, P->seed ^ 0x9E3779B97F4A7C15ul);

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
            compute_stats(cur, P, gen, rob, lut, &st);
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
    return last;
}
