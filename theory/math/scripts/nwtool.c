/* nwtool: neutral-network probes of evonet's genotype-phenotype map, for
 * theory/math/idea1_neighbourhoods.md.  Uses evonet's own grn.c/population.c,
 * so the map, the mutation kernel and the fitness classes are exactly the
 * simulator's (n = 10, bits = 10, target 1100110011, s = 5, p = 1, p_ctrl = 0.01,
 * cycle min, unless overridden by the evonet-style options after the mode).
 *
 * Genotypes are read from stdin, one per line: R1[0..n-1] R2[0..n-1].
 *
 * Modes (first argument):
 *   profile            for every genotype: d, nu (neutral), b (better),
 *                      del1 (exactly one class worse), del2 (>= 2 worse), q
 *                      (mean single-mutant fitness)
 *   walk T THIN BURN SEED
 *                      neutral walk (evonet's -null_walk proposal) from the first
 *                      genotype: BURN steps, then T steps, profile every THIN steps
 *   fv M T THIN BURN SEED
 *                      Fleming-Viot particle system for the quasi-stationary law of
 *                      the walk killed at every non-neutral proposal (= Perron vector
 *                      of K_SS, the N = infinity, U -> 0 quasispecies on the plateau).
 *                      M walkers start from the first genotype after independent
 *                      BURN-step neutral walks.  Every THIN rounds prints round,
 *                      killed fraction (estimates 1 - mu_1) and the mean profile of
 *                      all walkers.
 *   fvq M T THIN BURN SEED KAPPA
 *                      SSWM quasi-stationary law on a plateau with upward exits:
 *                      per round each walker proposes one mutation; neutral ->
 *                      move with prob 1/KAPPA; fitter -> killed; worse -> stay.
 *                      Generator proportional to A_S - KAPPA diag(b) (Result 1c).
 *                      Killed fraction per round estimates E_QSD[b].
 *   shift K SEED       for every genotype, flip K random target genes (fresh draw
 *                      per genotype) and print the profile under the new target.
 *   rwalk L SEED       for every genotype print the end point of an L-step
 *                      neutral walk (for nulls).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <gsl/gsl_rng.h>
#include "evonet.h"

static params P;
static double lut[MAX_GENES + 1];

typedef struct { double nu, b, d1, d2, q; } prof;

static void profile(const indiv *x, prof *o)
{
    double w_site = 1.0 / (2.0 * P.n);
    indiv m;
    memset(o, 0, sizeof *o);
    for (int i = 0; i < P.n; ++i)
        for (int which = 0; which < 2; ++which)
            for (int bit = 0; bit < P.bits; ++bit) {
                double w = w_site * (bit == 0 ? P.p_ctrl : (1.0 - P.p_ctrl) / (P.bits - 1));
                if (w == 0.0) continue;
                m = *x;
                if (which == 0) m.r1[i] ^= 1u << bit; else m.r2[i] ^= 1u << bit;
                evaluate(&m, &P, lut);
                int dd = m.dist - x->dist;
                if (dd == 0) o->nu += w;
                else if (dd < 0) o->b += w;
                else if (dd == 1) o->d1 += w;
                else o->d2 += w;
                o->q += w * m.fitness;
            }
}

static int read_geno(indiv *x)
{
    memset(x, 0, sizeof *x);
    for (int k = 0; k < 2 * P.n; ++k) {
        unsigned v;
        if (scanf("%u", &v) != 1) return 0;
        if (k < P.n) x->r1[k] = v; else x->r2[k - P.n] = v;
    }
    evaluate(x, &P, lut);
    return 1;
}

static void print_geno(const indiv *x)
{
    for (int k = 0; k < P.n; ++k) printf("%u ", x->r1[k]);
    for (int k = 0; k < P.n; ++k) printf("%u%c", x->r2[k], k == P.n - 1 ? '\n' : ' ');
}

static int same(double a, double b) { double t = 1e-12 * (a > 0 ? a : 1); return b >= a - t && b <= a + t; }

static void step_neutral(indiv *x, gsl_rng *r)
{
    indiv m = *x;
    mutate(&m, &P, r, 1);
    evaluate(&m, &P, lut);
    if (same(x->fitness, m.fitness)) *x = m;
}

int main(int argc, char **argv)
{
    if (argc < 2) { fprintf(stderr, "usage: see source\n"); return 1; }
    const char *mode = argv[1];
    int nfix = 0;
    if (!strcmp(mode, "walk")) nfix = 4;
    else if (!strcmp(mode, "fv")) nfix = 5;
    else if (!strcmp(mode, "fvq")) nfix = 6;
    else if (!strcmp(mode, "shift") || !strcmp(mode, "rwalk")) nfix = 2;
    char *defs[] = {"nwtool", "-n", "10", "-bits", "10", "-target", "1100110011", "-s", "5",
                    "-p", "1"};
    int nd = sizeof defs / sizeof *defs;
    int extra = argc - 2 - nfix;
    char **av = malloc(sizeof(char *) * (nd + (extra > 0 ? extra : 0) + 1));
    for (int i = 0; i < nd; ++i) av[i] = defs[i];
    for (int i = 0; i < extra; ++i) av[nd + i] = argv[2 + nfix + i];
    char err[512];
    params_default(&P);
    if (params_parse(&P, nd + extra, av, err, sizeof err) || params_validate(&P, err, sizeof err)) {
        fprintf(stderr, "%s\n", err); return 1;
    }
    fitness_table(&P, lut);
    gsl_rng *r = gsl_rng_alloc(gsl_rng_mt19937);
    prof o;
    indiv x;

    if (!strcmp(mode, "profile")) {
        printf("d\tnu\tb\tdel1\tdel2\tq\n");
        while (read_geno(&x)) {
            profile(&x, &o);
            printf("%d\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\n", x.dist, o.nu, o.b, o.d1, o.d2, o.q);
        }
    } else if (!strcmp(mode, "shift")) {
        int K = atoi(argv[2]);
        gsl_rng_set(r, strtoul(argv[3], NULL, 10));
        uint32_t t0 = P.target;
        printf("d_old\td\tnu\tb\tdel1\tdel2\tq\n");
        while (read_geno(&x)) {
            int dold = x.dist;
            P.target = t0;
            shift_target(&P, K, r);
            evaluate(&x, &P, lut);
            profile(&x, &o);
            printf("%d\t%d\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\n", dold, x.dist, o.nu, o.b, o.d1, o.d2, o.q);
            P.target = t0;
        }
    } else if (!strcmp(mode, "rwalk")) {
        long L = atol(argv[2]);
        gsl_rng_set(r, strtoul(argv[3], NULL, 10));
        while (read_geno(&x)) {
            for (long t = 0; t < L; ++t) step_neutral(&x, r);
            print_geno(&x);
        }
    } else if (!strcmp(mode, "walk")) {
        long T = atol(argv[2]), thin = atol(argv[3]), burn = atol(argv[4]);
        gsl_rng_set(r, strtoul(argv[5], NULL, 10));
        if (!read_geno(&x)) return 1;
        for (long t = 0; t < burn; ++t) step_neutral(&x, r);
        printf("t\td\tnu\tb\tdel1\tdel2\tq\n");
        for (long t = 0; t <= T; ++t) {
            if (t % thin == 0) {
                profile(&x, &o);
                printf("%ld\t%d\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\n", t, x.dist, o.nu, o.b, o.d1, o.d2, o.q);
            }
            step_neutral(&x, r);
        }
    } else if (!strcmp(mode, "fv") || !strcmp(mode, "fvq")) {
        int M = atoi(argv[2]);
        long T = atol(argv[3]), thin = atol(argv[4]), burn = atol(argv[5]);
        gsl_rng_set(r, strtoul(argv[6], NULL, 10));
        double kappa = !strcmp(mode, "fvq") ? atof(argv[7]) : 1.0;
        int q = !strcmp(mode, "fvq");
        if (!read_geno(&x)) return 1;
        indiv *w = malloc(sizeof(indiv) * M);
        int *dead = malloc(sizeof(int) * M);
        for (int i = 0; i < M; ++i) {
            w[i] = x;
            for (long t = 0; t < burn; ++t) step_neutral(&w[i], r);
        }
        printf("round\tkilled\tnu\tb\tdel1\tdel2\tq\n");
        long killed_acc = 0, rounds_acc = 0;
        for (long t = 1; t <= T; ++t) {
            int nk = 0;
            for (int i = 0; i < M; ++i) {
                indiv m = w[i];
                mutate(&m, &P, r, 1);
                evaluate(&m, &P, lut);
                dead[i] = 0;
                if (same(w[i].fitness, m.fitness)) {
                    if (!q || gsl_rng_uniform(r) < 1.0 / kappa) w[i] = m;
                } else if (!q || m.fitness > w[i].fitness) {
                    dead[i] = 1; ++nk;
                }
            }
            if (nk == M) { fprintf(stderr, "all killed\n"); return 1; }
            for (int i = 0; i < M; ++i)
                if (dead[i]) {
                    int j;
                    do j = (int)gsl_rng_uniform_int(r, M); while (dead[j]);
                    w[i] = w[j];
                }
            killed_acc += nk; rounds_acc += M;
            if (t % thin == 0) {
                prof s = {0, 0, 0, 0, 0};
                for (int i = 0; i < M; ++i) {
                    profile(&w[i], &o);
                    s.nu += o.nu / M; s.b += o.b / M; s.d1 += o.d1 / M; s.d2 += o.d2 / M; s.q += o.q / M;
                }
                printf("%ld\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\n", t, (double)killed_acc / rounds_acc,
                       s.nu, s.b, s.d1, s.d2, s.q);
                fflush(stdout);
                killed_acc = rounds_acc = 0;
            }
        }
    }
    gsl_rng_free(r);
    return 0;
}
