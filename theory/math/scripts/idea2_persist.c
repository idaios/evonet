/*
 * idea2_persist.c -- one-generation propagation of the fragility deviation
 * along the Feynman-Kac (selected) lineage, by nested Monte Carlo
 * (idea2_transmission.md, Theorem 7 and its discussion).
 *
 * For every genotype g of the pool (or a selection):
 *   eps(g)      = rel[class g] * sum_b h_g(b) V[b] - Vcls[class g]     (R2BIG offspring)
 *   prop(g)     = E[ eps(G1) ]  over R1 children G1 of g, each eps(G1) from R2 grandchildren
 *   prop_c0(g)  = the same restricted to children in class 0 (the population regression rho
 *                 of the draft only uses class-0 offspring), and the fraction of children in class 0
 * where rel[b] = w_b / wbar and V, Vcls are class-level values passed on the command line
 * (V = v_{m-1}, Vcls = v_m for the lag m of interest).
 *
 * Usage: idea2_persist POOL MU WBAR V0,..,V10 VC0,..,VC10 R1 R2 R2BIG SEED i1,i2,...
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include "evonet.h"

static void setup(params *P, double mu)
{
    memset(P, 0, sizeof *P);
    P->model = MODEL_GRN; P->n = 10; P->bits = 10;
    P->init_state = (1u << 10) - 1u; P->cycle_fit = CYCLE_MIN;
    P->mu = mu; P->p_ctrl = 0.01; P->s = 5.0; P->p = 1.0; P->key_genes = 10;
    const char *t = "1100110011";
    for (int i = 0; i < 10; ++i) if (t[i] == '1') P->target |= 1u << i;
}

static void parse(const char *s, double *v)
{
    char *e;
    for (int i = 0; i < 11; ++i) { v[i] = strtod(s, &e); s = (*e == ',') ? e + 1 : e; }
}

static double eps_of(const indiv *g, const params *P, const double *lut, gsl_rng *r, long R,
                     const double *rel, const double *V, const double *Vc)
{
    double s = 0.0;
    for (long k = 0; k < R; ++k) {
        indiv c = *g;
        mutate(&c, P, r, (int)gsl_ran_poisson(r, P->mu));
        evaluate(&c, P, lut);
        s += V[c.dist];
    }
    return rel[g->dist] * s / R - Vc[g->dist];
}

int main(int argc, char **argv)
{
    if (argc < 12) { fprintf(stderr, "usage: see source\n"); return 1; }
    double mu = atof(argv[2]), wbar = atof(argv[3]);
    double V[11], Vc[11], rel[11];
    parse(argv[4], V); parse(argv[5], Vc);
    long R1 = atol(argv[6]), R2 = atol(argv[7]), R2B = atol(argv[8]);
    params P; setup(&P, mu);
    double lut[MAX_GENES + 1]; fitness_table(&P, lut);
    for (int b = 0; b < 11; ++b) rel[b] = lut[b] / wbar;
    gsl_rng *r = gsl_rng_alloc(gsl_rng_mt19937);
    gsl_rng_set(r, strtoul(argv[9], NULL, 10));

    static indiv pool[20000];
    FILE *f = fopen(argv[1], "r");
    int N = 0;
    for (;;) {
        unsigned v[20]; int k;
        for (k = 0; k < 20; ++k) if (fscanf(f, "%u", &v[k]) != 1) break;
        if (k < 20) break;
        memset(&pool[N], 0, sizeof(indiv));
        for (int i = 0; i < 10; ++i) { pool[N].r1[i] = v[i]; pool[N].r2[i] = v[10 + i]; }
        evaluate(&pool[N], &P, lut);
        ++N;
    }
    fclose(f);
    printf("index\tdist\teps\tprop\tprop_c0\tfrac_c0\n");
    char *s = argv[10];
    while (*s) {
        int i = (int)strtol(s, &s, 10);
        if (*s == ',') ++s;
        double e = eps_of(&pool[i], &P, lut, r, R2B, rel, V, Vc);
        double pr = 0.0, pc = 0.0; long nc = 0;
        for (long k = 0; k < R1; ++k) {
            indiv c = pool[i];
            mutate(&c, &P, r, (int)gsl_ran_poisson(r, mu));
            evaluate(&c, &P, lut);
            double ec = eps_of(&c, &P, lut, r, R2, rel, V, Vc);
            pr += ec;
            if (c.dist == 0) { pc += ec; ++nc; }
        }
        printf("%d\t%d\t%.8g\t%.8g\t%.8g\t%.6g\n", i, pool[i].dist, e, pr / R1,
               nc ? pc / nc : NAN, (double)nc / R1);
        fflush(stdout);
    }
    gsl_rng_free(r);
    return 0;
}
