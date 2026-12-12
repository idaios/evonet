#include <stdlib.h>
#include <string.h>
#include <errno.h>
#include <gsl/gsl_randist.h>
#include "evonet.h"

uint32_t region_mask(int bits)
{
    return bits >= 32 ? 0xFFFFFFFFu : ((1u << bits) - 1u);
}

/* Applies exactly n_mutations point mutations.
 * GRN: pick a gene and a region (R1/R2) uniformly; with probability p_ctrl
 * flip the control bit (bit 0), otherwise flip one binding bit chosen
 * uniformly from 1..bits-1. Flips are symmetric (0->1 and 1->0).
 * Direct: flip one phenotype bit chosen uniformly. */
void mutate(indiv *x, const params *P, gsl_rng *r, int n_mutations)
{
    for (int k = 0; k < n_mutations; ++k) {
        if (P->model == MODEL_DIRECT) {
            x->pheno ^= 1u << gsl_rng_uniform_int(r, P->n);
            continue;
        }
        int gene = (int)gsl_rng_uniform_int(r, P->n);
        int which = (int)gsl_rng_uniform_int(r, 2);
        int bit;
        if (gsl_rng_uniform(r) < P->p_ctrl)
            bit = 0;
        else
            bit = 1 + (int)gsl_rng_uniform_int(r, P->bits - 1);
        if (which == 0)
            x->r1[gene] ^= 1u << bit;
        else
            x->r2[gene] ^= 1u << bit;
    }
}

/* Recombination at the level of genes: a gene's R1 and R2 are inherited
 * together. FREE: every gene from either parent with probability 1/2.
 * CROSSOVER: one breakpoint k in 1..n-1; genes < k from a, the rest from b. */
void recombine(indiv *child, const indiv *a, const indiv *b, const params *P, gsl_rng *r)
{
    int k = (P->recomb_mode == RECOMB_CROSSOVER) ? 1 + (int)gsl_rng_uniform_int(r, P->n - 1) : 0;

    if (P->model == MODEL_DIRECT)
        child->pheno = 0;
    for (int i = 0; i < P->n; ++i) {
        const indiv *src;
        if (P->recomb_mode == RECOMB_CROSSOVER)
            src = (i < k) ? a : b;
        else
            src = gsl_rng_uniform_int(r, 2) ? b : a;
        if (P->model == MODEL_DIRECT) {
            child->pheno |= src->pheno & (1u << i);
        } else {
            child->r1[i] = src->r1[i];
            child->r2[i] = src->r2[i];
        }
    }
}

static void random_genotype(indiv *x, const params *P, gsl_rng *r)
{
    unsigned long range = (unsigned long)P->init_max - P->init_min + 1ul;
    memset(x, 0, sizeof *x);
    for (int i = 0; i < P->n; ++i) {
        x->r1[i] = P->init_min + (uint32_t)gsl_rng_uniform_int(r, range);
        x->r2[i] = P->init_min + (uint32_t)gsl_rng_uniform_int(r, range);
    }
}

/* File format: one individual per line, 2n non-negative integers separated
 * by white space: R1[0..n-1] then R2[0..n-1]. Blank lines and lines
 * starting with '#' are skipped. The file must hold at least N individuals;
 * only the first N are used. */
static int read_genotypes(population *pop, const params *P, char *err, size_t errlen)
{
    FILE *f = fopen(P->init_file, "r");
    if (!f) {
        snprintf(err, errlen, "cannot open genotype file '%s': %s", P->init_file, strerror(errno));
        return -1;
    }
    char line[8192];
    int count = 0, lineno = 0;
    uint32_t mask = region_mask(P->bits);
    while (count < pop->N && fgets(line, sizeof line, f)) {
        ++lineno;
        char *s = line;
        while (*s == ' ' || *s == '\t') ++s;
        if (*s == '#' || *s == '\n' || *s == '\r' || *s == '\0')
            continue;
        indiv *x = &pop->ind[count];
        memset(x, 0, sizeof *x);
        for (int k = 0; k < 2 * P->n; ++k) {
            char *end;
            errno = 0;
            unsigned long v = (*s == '-') ? 0 : strtoul(s, &end, 10);
            if (*s == '-' || end == s || errno || v > mask) {
                snprintf(err, errlen, "%s line %d: expected %d integers in [0,%u], problem at value %d",
                         P->init_file, lineno, 2 * P->n, mask, k + 1);
                fclose(f);
                return -1;
            }
            if (k < P->n) x->r1[k] = (uint32_t)v;
            else          x->r2[k - P->n] = (uint32_t)v;
            s = end;
            while (*s == ' ' || *s == '\t') ++s;
        }
        if (*s != '\n' && *s != '\r' && *s != '\0') {
            snprintf(err, errlen, "%s line %d: more than %d values", P->init_file, lineno, 2 * P->n);
            fclose(f);
            return -1;
        }
        ++count;
    }
    fclose(f);
    if (count < pop->N) {
        snprintf(err, errlen, "%s holds %d individuals but N = %d", P->init_file, count, pop->N);
        return -1;
    }
    return 0;
}

int init_population(population *pop, const params *P, gsl_rng *r, char *err, size_t errlen)
{
    pop->N = P->N;
    pop->ind = calloc((size_t)P->N, sizeof(indiv));
    if (!pop->ind) {
        snprintf(err, errlen, "out of memory");
        return -1;
    }

    if (P->model == MODEL_DIRECT) {
        for (int i = 0; i < pop->N; ++i)
            pop->ind[i].pheno = P->init_pheno;
    } else if (P->init == INIT_FILE) {
        if (read_genotypes(pop, P, err, errlen) != 0)
            return -1;
    } else if (P->init == INIT_CLONAL) {
        random_genotype(&pop->ind[0], P, r);
        for (int i = 1; i < pop->N; ++i)
            pop->ind[i] = pop->ind[0];
    } else {
        for (int i = 0; i < pop->N; ++i)
            random_genotype(&pop->ind[i], P, r);
    }

    for (int i = 0; i < pop->N; ++i) {
        pop->ind[i].parent1 = pop->ind[i].parent2 = -1;
        pop->ind[i].n_mut = 0;
    }
    return 0;
}

/* Index of the first cumulative weight exceeding u. */
static int pick_weighted(const double *cum, int N, double u)
{
    int lo = 0, hi = N - 1;
    while (lo < hi) {
        int mid = lo + (hi - lo) / 2;
        if (cum[mid] > u) hi = mid;
        else              lo = mid + 1;
    }
    return lo;
}

/* Wright-Fisher generation: children->N offspring, each from one parent
 * (or two, with probability recomb) drawn with probability proportional to
 * fitness (selection) or uniformly (neutral). Then mutation and development.
 * cum must hold parents->N doubles. */
void reproduce(const population *parents, population *children, const params *P,
               int selection, gsl_rng *r, const double *lut, double *cum)
{
    int Np = parents->N;
    double total = 0.0;
    if (selection) {
        for (int i = 0; i < Np; ++i) {
            total += parents->ind[i].fitness;
            cum[i] = total;
        }
        if (!(total > 0.0))
            selection = 0;   /* all fitnesses underflowed to 0: sample uniformly */
    }

    for (int c = 0; c < children->N; ++c) {
        int p1 = selection ? pick_weighted(cum, Np, gsl_rng_uniform(r) * total)
                           : (int)gsl_rng_uniform_int(r, Np);
        int p2 = -1;
        indiv *child = &children->ind[c];

        if (P->recomb > 0.0 && gsl_rng_uniform(r) < P->recomb) {
            p2 = selection ? pick_weighted(cum, Np, gsl_rng_uniform(r) * total)
                           : (int)gsl_rng_uniform_int(r, Np);
            *child = parents->ind[p1];
            recombine(child, &parents->ind[p1], &parents->ind[p2], P, r);
        } else {
            *child = parents->ind[p1];
        }
        child->parent1 = p1;
        child->parent2 = p2;
        child->n_mut = (int)gsl_ran_poisson(r, P->mu);
        mutate(child, P, r, child->n_mut);
        evaluate(child, P, lut);
    }
}

static int key_words;   /* words per genotype key, for the qsort comparator */

static int cmp_key(const void *a, const void *b)
{
    return memcmp(a, b, (size_t)key_words * sizeof(uint32_t));
}

/* Number of distinct genotypes (exact, O(N log N)). */
int count_genotypes(const population *pop, const params *P)
{
    if (pop->N == 0) return 0;
    key_words = (P->model == MODEL_DIRECT) ? 1 : 2 * P->n;
    uint32_t *keys = malloc((size_t)pop->N * key_words * sizeof(uint32_t));
    if (!keys) return -1;
    for (int i = 0; i < pop->N; ++i) {
        uint32_t *k = keys + (size_t)i * key_words;
        if (P->model == MODEL_DIRECT) {
            k[0] = pop->ind[i].pheno;
        } else {
            memcpy(k, pop->ind[i].r1, P->n * sizeof(uint32_t));
            memcpy(k + P->n, pop->ind[i].r2, P->n * sizeof(uint32_t));
        }
    }
    qsort(keys, pop->N, key_words * sizeof(uint32_t), cmp_key);
    int distinct = 1;
    for (int i = 1; i < pop->N; ++i)
        if (memcmp(keys + (size_t)i * key_words, keys + (size_t)(i - 1) * key_words,
                   key_words * sizeof(uint32_t)) != 0)
            ++distinct;
    free(keys);
    return distinct;
}
