#include <math.h>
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
