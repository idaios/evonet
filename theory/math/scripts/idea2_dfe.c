/*
 * idea2_dfe.c -- exact single-mutant distribution of fitness classes (the
 * mutational spectrum, "DFE") of evonet genotypes, weighted by the
 * probability of each single mutation under evonet's mutation model
 * (gene, region uniform; control bit w.p. p_ctrl, else a uniform binding bit).
 * Same weights as neighbourhood() in src/grn.c.
 *
 * Optional second part: exact class distribution of double mutants (two
 * successive independent single mutations), to measure epistasis between
 * deleterious mutations.
 *
 * Usage: idea2_dfe GENOFILE [double]
 * Output per genotype: index dist m0..m10 [dd0..dd10]
 *   m_b = P(a random single mutant is in class b)
 * Model constants as in idea2_fk.c (n=10, bits=10, target 1100110011, s=5, p=1).
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "evonet.h"

static void setup(params *P)
{
    memset(P, 0, sizeof *P);
    P->model = MODEL_GRN; P->n = 10; P->bits = 10;
    P->init_state = (1u << 10) - 1u; P->cycle_fit = CYCLE_MIN;
    P->p_ctrl = 0.01; P->s = 5.0; P->p = 1.0; P->key_genes = 10;
    const char *t = "1100110011";
    for (int i = 0; i < 10; ++i) if (t[i] == '1') P->target |= 1u << i;
}

/* enumerate single mutants: callback with weight */
static int nsites(const params *P) { return 2 * P->n * P->bits; }
static double site(const params *P, const indiv *x, int k, indiv *m)
{
    int i = k / (2 * P->bits), which = (k / P->bits) % 2, bit = k % P->bits;
    double w = (1.0 / (2.0 * P->n)) * (bit == 0 ? P->p_ctrl : (1.0 - P->p_ctrl) / (P->bits - 1));
    *m = *x;
    if (which == 0) m->r1[i] ^= 1u << bit; else m->r2[i] ^= 1u << bit;
    return w;
}

int main(int argc, char **argv)
{
    if (argc < 2) { fprintf(stderr, "usage: %s GENOFILE [double]\n", argv[0]); return 1; }
    int dbl = argc > 2 && strcmp(argv[2], "double") == 0;
    params P; setup(&P);
    double lut[MAX_GENES + 1]; fitness_table(&P, lut);
    FILE *f = fopen(argv[1], "r");
    if (!f) { perror(argv[1]); return 1; }
    printf("index\tdist");
    for (int d = 0; d <= 10; ++d) printf("\tm%d", d);
    if (dbl) for (int d = 0; d <= 10; ++d) printf("\tdd%d", d);
    printf("\n");
    int idx = 0;
    for (;;) {
        unsigned v[20]; int k;
        for (k = 0; k < 20; ++k) if (fscanf(f, "%u", &v[k]) != 1) break;
        if (k < 20) break;
        indiv x; memset(&x, 0, sizeof x);
        for (int i = 0; i < 10; ++i) { x.r1[i] = v[i]; x.r2[i] = v[10 + i]; }
        evaluate(&x, &P, lut);
        double h[11] = {0}, hh[11] = {0};
        indiv m, mm;
        for (int a = 0; a < nsites(&P); ++a) {
            double wa = site(&P, &x, a, &m);
            evaluate(&m, &P, lut);
            h[m.dist] += wa;
            if (dbl)
                for (int b = 0; b < nsites(&P); ++b) {
                    double wb = site(&P, &m, b, &mm);
                    evaluate(&mm, &P, lut);
                    hh[mm.dist] += wa * wb;
                }
        }
        printf("%d\t%d", idx++, x.dist);
        for (int d = 0; d <= 10; ++d) printf("\t%.8g", h[d]);
        if (dbl) for (int d = 0; d <= 10; ++d) printf("\t%.8g", hh[d]);
        printf("\n");
    }
    fclose(f);
    return 0;
}
