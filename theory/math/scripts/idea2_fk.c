/*
 * idea2_fk.c -- Feynman-Kac ("many-to-one" / spine) Monte Carlo of expected
 * pedigree contributions in evonet (theory/math/idea2_transmission.md, Thm 1).
 *
 *   c_k(g) = E_g[ prod_{t=0}^{k-1} w(G_t) / wbar ],
 *
 * where G_0 = g and the spine G_{t+1} is ONE random offspring of G_t built
 * exactly as evonet builds offspring: with prob r it is a recombinant with a
 * mate drawn from the (fixed, stationary) pool with prob. proportional to
 * fitness, the focal genome taking the role of parent 1 or 2 with prob. 1/2;
 * then Poisson(mu) mutations; then development.
 *
 * Build (scratch copy of the repo, src/ next to this file's object):
 *   gcc -O2 -std=c11 -D_POSIX_C_SOURCE=200809L -Isrc idea2_fk.c src/grn.c \
 *       src/population.c -lgsl -lgslcblas -lm -o idea2_fk
 *
 * Usage: idea2_fk POOLFILE MU R MODE(none|free|crossover) WBAR KMAX PATHS SEED
 *                 [SELECT: all | i1,i2,...]
 *   POOLFILE: one genotype per line, R1[0..9] R2[0..9] (evonet -init_file format)
 *   WBAR <= 0: use the pool mean fitness.
 * Output (stdout, TSV): index dist fitness h0..h10 (class distribution of the
 *   first spine step = one random offspring) c<k> for lags 1,2,5,10,20,50,100,KMAX,
 *   then lin<k>: the first-order (linearised) FK, E[1 + sum_{t<k} (W_t - 1)], same lags.
 * Model constants: n = 10, bits = 10, target 1100110011, s = 5, p = 1, p_ctrl = 0.01,
 *   init_state all on, cycle min (the settings of results/transmission).
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include "evonet.h"

#define MAXPOOL 20000

static indiv pool[MAXPOOL];
static double cum[MAXPOOL];

static void setup(params *P, double mu, double r, const char *mode)
{
    memset(P, 0, sizeof *P);
    P->model = MODEL_GRN;
    P->n = 10;
    P->bits = 10;
    P->init_state = (1u << 10) - 1u;
    P->cycle_fit = CYCLE_MIN;
    P->mu = mu;
    P->p_ctrl = 0.01;
    P->recomb = r;
    P->recomb_mode = strcmp(mode, "crossover") == 0 ? RECOMB_CROSSOVER : RECOMB_FREE;
    P->s = 5.0;
    P->p = 1.0;
    P->key_genes = 10;
    /* target 1100110011, gene 0 first */
    const char *t = "1100110011";
    P->target = 0;
    for (int i = 0; i < 10; ++i)
        if (t[i] == '1') P->target |= 1u << i;
}

int main(int argc, char **argv)
{
    if (argc < 9) {
        fprintf(stderr, "usage: %s POOL MU R MODE WBAR KMAX PATHS SEED [all|i,j,...]\n", argv[0]);
        return 1;
    }
    double mu = atof(argv[2]);
    double r = strcmp(argv[4], "none") == 0 ? 0.0 : atof(argv[3]);
    double wbar = atof(argv[5]);
    int K = atoi(argv[6]);
    long R = atol(argv[7]);
    unsigned long seed = strtoul(argv[8], NULL, 10);
    params P;
    setup(&P, mu, r, argv[4]);
    double lut[MAX_GENES + 1];
    fitness_table(&P, lut);

    FILE *f = fopen(argv[1], "r");
    if (!f) { perror(argv[1]); return 1; }
    int N = 0;
    while (N < MAXPOOL) {
        unsigned v[20];
        int k;
        for (k = 0; k < 20; ++k)
            if (fscanf(f, "%u", &v[k]) != 1) break;
        if (k < 20) break;
        memset(&pool[N], 0, sizeof(indiv));
        for (int i = 0; i < 10; ++i) { pool[N].r1[i] = v[i]; pool[N].r2[i] = v[10 + i]; }
        evaluate(&pool[N], &P, lut);
        ++N;
    }
    fclose(f);
    double tot = 0.0;
    for (int i = 0; i < N; ++i) cum[i] = (tot += pool[i].fitness);
    if (wbar <= 0) wbar = tot / N;

    int *sel = malloc(sizeof(int) * N), ns = 0;
    if (argc > 9 && strcmp(argv[9], "all") != 0) {
        char *s = argv[9];
        while (*s) { sel[ns++] = (int)strtol(s, &s, 10); if (*s == ',') ++s; }
    } else {
        for (int i = 0; i < N; ++i) sel[ns++] = i;
    }

    static const int lagset[] = {1, 2, 5, 10, 20, 50, 100};
    int lags[16], nl = 0;
    for (int j = 0; j < 7; ++j) if (lagset[j] < K) lags[nl++] = lagset[j];
    lags[nl++] = K;

    gsl_rng *rng = gsl_rng_alloc(gsl_rng_mt19937);
    gsl_rng_set(rng, seed);
    printf("index\tdist\tfitness");
    for (int d = 0; d <= 10; ++d) printf("\th%d", d);
    for (int l = 0; l < nl; ++l) printf("\tc%d", lags[l]);
    for (int l = 0; l < nl; ++l) printf("\tlin%d", lags[l]);
    printf("\n");

    double *acc = calloc((size_t)K + 1, sizeof(double));
    double *accl = calloc((size_t)K + 1, sizeof(double));
    for (int q = 0; q < ns; ++q) {
        int i = sel[q];
        double h[11] = {0};
        memset(acc, 0, sizeof(double) * (K + 1));
        memset(accl, 0, sizeof(double) * (K + 1));
        for (long p = 0; p < R; ++p) {
            indiv G = pool[i];
            double wt = 1.0, lin = 1.0;
            for (int t = 0; t < K; ++t) {
                wt *= G.fitness / wbar;
                lin += G.fitness / wbar - 1.0;   /* first-order (linearised) FK */
                acc[t + 1] += wt;
                accl[t + 1] += lin;
                if (t + 1 == K) break;
                indiv ch = G;
                if (r > 0.0 && gsl_rng_uniform(rng) < r) {
                    int j = pick_weighted(cum, N, gsl_rng_uniform(rng) * tot);
                    if (gsl_rng_uniform(rng) < 0.5) recombine(&ch, &G, &pool[j], &P, rng);
                    else                            recombine(&ch, &pool[j], &G, &P, rng);
                }
                mutate(&ch, &P, rng, (int)gsl_ran_poisson(rng, mu));
                evaluate(&ch, &P, lut);
                if (t == 0) h[ch.dist] += 1.0 / R;
                G = ch;
            }
        }
        printf("%d\t%d\t%.8g", i, pool[i].dist, pool[i].fitness);
        for (int d = 0; d <= 10; ++d) printf("\t%.6g", h[d]);
        for (int l = 0; l < nl; ++l) printf("\t%.8g", acc[lags[l]] / R);
        for (int l = 0; l < nl; ++l) printf("\t%.8g", accl[lags[l]] / R);
        printf("\n");
        fflush(stdout);
    }
    gsl_rng_free(rng);
    free(acc); free(accl); free(sel);
    return 0;
}
