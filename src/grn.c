#include <math.h>
#include <stdlib.h>
#include "evonet.h"

/* Signed integer interaction strength of regulator j on target i.
 * Integer arithmetic keeps development exact: normalising by (bits-1)
 * does not change the sign of any sum, so it is only applied for output. */
int interaction(uint32_t r1_i, uint32_t r2_j)
{
    if (!(r1_i & 1u))
        return 0;
    int strength = __builtin_popcount((r1_i >> 1) & (r2_j >> 1));
    return (r2_j & 1u) ? strength : -strength;
}

void interaction_matrix(const indiv *x, int n, int W[MAX_GENES][MAX_GENES])
{
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            W[i][j] = interaction(x->r1[i], x->r2[j]);
}

uint32_t develop_step(int W[MAX_GENES][MAX_GENES], int n, uint32_t s)
{
    uint32_t next = 0;
    for (int i = 0; i < n; ++i) {
        int sum = 0;
        for (int j = 0; j < n; ++j)
            if (s & (1u << j))
                sum += W[i][j];
        if (sum > 0)
            next |= 1u << i;
    }
    return next;
}

/* Brent's cycle detection: O(mu + lambda) steps, O(1) memory, and it always
 * terminates because the state space is finite. */
int find_attractor(int W[MAX_GENES][MAX_GENES], int n, uint32_t init, uint32_t *first)
{
    long power = 1, lam = 1;
    uint32_t tortoise = init;
    uint32_t hare = develop_step(W, n, init);

    while (tortoise != hare) {
        if (power == lam) {
            tortoise = hare;
            power *= 2;
            lam = 0;
        }
        hare = develop_step(W, n, hare);
        ++lam;
    }

    /* locate the first state of the cycle */
    tortoise = hare = init;
    for (long i = 0; i < lam; ++i)
        hare = develop_step(W, n, hare);
    while (tortoise != hare) {
        tortoise = develop_step(W, n, tortoise);
        hare = develop_step(W, n, hare);
    }
    *first = tortoise;
    return (int)lam;
}

void fitness_table(const params *P, double *lut)
{
    for (int d = 0; d <= P->key_genes; ++d)
        lut[d] = exp(-pow((double)d, P->p) / P->s);
}

static uint32_t key_mask(const params *P)
{
    return P->key_genes >= 32 ? 0xFFFFFFFFu : ((1u << P->key_genes) - 1u);
}

int phenotype_distance(uint32_t pheno, const params *P)
{
    return __builtin_popcount((pheno ^ P->target) & key_mask(P));
}

/* Develops x (GRN model) and assigns pheno, period, dist and fitness.
 * For a cyclic attractor the representative phenotype is the cycle state
 * farthest from the target; fitness is that state's fitness (CYCLE_MIN) or
 * the mean fitness over the cycle (CYCLE_MEAN). */
void evaluate(indiv *x, const params *P, const double *lut)
{
    if (P->model == MODEL_DIRECT) {
        x->period = 1;
        x->dist = phenotype_distance(x->pheno, P);
        x->fitness = lut[x->dist];
        return;
    }

    int W[MAX_GENES][MAX_GENES];
    uint32_t state;
    interaction_matrix(x, P->n, W);
    int period = find_attractor(W, P->n, P->init_state, &state);

    uint32_t worst = state;
    int worst_d = phenotype_distance(state, P);
    double sum_fit = lut[worst_d];
    for (int k = 1; k < period; ++k) {
        state = develop_step(W, P->n, state);
        int d = phenotype_distance(state, P);
        sum_fit += lut[d];
        if (d > worst_d) {
            worst_d = d;
            worst = state;
        }
    }

    x->period = period;
    x->pheno = worst;
    x->dist = worst_d;
    x->fitness = (P->cycle_fit == CYCLE_MEAN) ? sum_fit / period : lut[worst_d];
}

static void classify(double f0, double f, double w, double *better, double *neutral, double *worse)
{
    double tol = 1e-12 * (f0 > 0 ? f0 : 1.0);
    if (f > f0 + tol)      *better += w;
    else if (f < f0 - tol) *worse += w;
    else                   *neutral += w;
}

void neighbourhood(const indiv *x, const params *P, const double *lut,
                   double *better, double *neutral, double *worse, double *mean_fit)
{
    *better = *neutral = *worse = 0.0;
    double mf = 0.0;
    indiv m;

    if (P->model == MODEL_DIRECT) {
        for (int i = 0; i < P->n; ++i) {
            m = *x;
            m.pheno ^= 1u << i;
            evaluate(&m, P, lut);
            classify(x->fitness, m.fitness, 1.0 / P->n, better, neutral, worse);
            mf += m.fitness / P->n;
        }
        if (mean_fit) *mean_fit = mf;
        return;
    }

    /* mutate() picks gene and region uniformly, then the control bit with
     * probability p_ctrl or one of the bits-1 binding bits uniformly */
    double w_site = 1.0 / (2.0 * P->n);
    for (int i = 0; i < P->n; ++i)
        for (int which = 0; which < 2; ++which)
            for (int bit = 0; bit < P->bits; ++bit) {
                double w = w_site * (bit == 0 ? P->p_ctrl : (1.0 - P->p_ctrl) / (P->bits - 1));
                if (w == 0.0) continue;
                m = *x;
                if (which == 0) m.r1[i] ^= 1u << bit;
                else            m.r2[i] ^= 1u << bit;
                evaluate(&m, P, lut);
                classify(x->fitness, m.fitness, w, better, neutral, worse);
                mf += w * m.fitness;
            }
    if (mean_fit) *mean_fit = mf;
}

static int same_fitness(double a, double b)
{
    double tol = 1e-12 * (a > 0 ? a : 1.0);
    return b >= a - tol && b <= a + tol;
}

void neutral_walk(indiv *x, const params *P, const double *lut, long steps, gsl_rng *r)
{
    double f0 = x->fitness;
    indiv m;
    for (long t = 0; t < steps; ++t) {
        m = *x;
        mutate(&m, P, r, 1);
        evaluate(&m, P, lut);
        if (same_fitness(f0, m.fitness))
            *x = m;
    }
}

void neighbourhood2(const indiv *x, const params *P, const double *lut, long samples,
                    gsl_rng *r, double *better, double *staged)
{
    long nb = 0, ns = 0;
    double tol = 1e-12 * (x->fitness > 0 ? x->fitness : 1.0);
    indiv m;
    for (long t = 0; t < samples; ++t) {
        m = *x;
        mutate(&m, P, r, 1);
        evaluate(&m, P, lut);
        int first_neutral = same_fitness(x->fitness, m.fitness);
        mutate(&m, P, r, 1);
        evaluate(&m, P, lut);
        if (m.fitness > x->fitness + tol) {
            ++nb;
            if (first_neutral) ++ns;
        }
    }
    *better = samples ? (double)nb / samples : NAN;
    *staged = samples ? (double)ns / samples : NAN;
}

void shift_target(params *P, int k, gsl_rng *r)
{
    int genes[MAX_GENES];
    for (int i = 0; i < P->key_genes; ++i) genes[i] = i;
    if (k > P->key_genes) k = P->key_genes;
    for (int j = 0; j < k; ++j) {          /* partial Fisher-Yates */
        int t = j + (int)gsl_rng_uniform_int(r, P->key_genes - j);
        int g = genes[t]; genes[t] = genes[j]; genes[j] = g;
        P->target ^= 1u << g;
    }
}

double adjacency_ratio(const indiv *x, int n)
{
    if (n < 3) return NAN;
    int W[MAX_GENES][MAX_GENES];
    interaction_matrix(x, n, W);
    double adj = 0.0, all = 0.0;
    int nadj = 0, nall = 0;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            if (i == j) continue;
            double a = abs(W[i][j]);
            all += a; ++nall;
            if (abs(i - j) == 1) { adj += a; ++nadj; }
        }
    if (all == 0.0) return NAN;
    return (adj / nadj) / (all / nall);
}
