/* Unit tests for the evonet core. Build and run with `make test`. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <gsl/gsl_rng.h>
#include "evonet.h"

static int failures = 0, checks = 0;

#define CHECK(cond, ...) do { ++checks; if (!(cond)) { ++failures; \
    fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__); fprintf(stderr, __VA_ARGS__); \
    fprintf(stderr, "\n"); } } while (0)

static params base_params(int n)
{
    params P;
    char err[256];
    params_default(&P);
    P.n = n;
    P.seed = 12345;
    if (params_validate(&P, err, sizeof err)) { fprintf(stderr, "validate: %s\n", err); exit(1); }
    return P;
}

static gsl_rng *rng(unsigned long seed)
{
    gsl_rng *r = gsl_rng_alloc(gsl_rng_mt19937);
    gsl_rng_set(r, seed);
    return r;
}

/* ---------------------------------------------------------------- */
static void test_interaction(void)
{
    /* control bit of R1 off: no regulation at all */
    CHECK(interaction(0x6u, 0x7u) == 0, "R1 control bit 0 must give 0");
    /* R1 = 0b1011 (binding bits {1,3}... after >>1: 0b101), R2 = 0b0111 (>>1: 0b011) */
    CHECK(interaction(0xBu, 0x7u) == 1, "overlap 1, activator -> +1, got %d", interaction(0xBu, 0x7u));
    CHECK(interaction(0xBu, 0x6u) == -1, "overlap 1, repressor -> -1, got %d", interaction(0xBu, 0x6u));
    /* full overlap over 29 binding bits */
    uint32_t full = region_mask(30);
    CHECK(interaction(full, full) == 29, "max strength 29 for 30 bits");
    CHECK(interaction(full, full & ~1u) == -29, "min strength -29");
    /* legacy example: R1 = 11, R2 = 10 -> repression of strength 2 */
    CHECK(interaction(11u, 10u) == -2, "legacy 11/10 -> -2");
}

/* builds an n-gene individual from explicit R1/R2 values */
static indiv make(int n, const uint32_t *r1, const uint32_t *r2)
{
    indiv x;
    memset(&x, 0, sizeof x);
    for (int i = 0; i < n; ++i) { x.r1[i] = r1[i]; x.r2[i] = r2[i]; }
    return x;
}

static void test_development(void)
{
    int W[MAX_GENES][MAX_GENES];
    uint32_t s;

    /* empty network: everything switches off and stays off */
    {
        uint32_t r1[3] = {0, 0, 0}, r2[3] = {0, 0, 0};
        indiv x = make(3, r1, r2);
        interaction_matrix(&x, 3, W);
        int per = find_attractor(W, 3, 0x7u, &s);
        CHECK(per == 1 && s == 0, "empty network -> fixed point 000 (period %d, state %u)", per, s);
    }
    /* self-activating gene 0, others empty -> 100 */
    {
        uint32_t r1[3] = {3, 0, 0}, r2[3] = {3, 0, 0};
        indiv x = make(3, r1, r2);
        interaction_matrix(&x, 3, W);
        int per = find_attractor(W, 3, 0x7u, &s);
        CHECK(per == 1 && s == 0x1u, "self-activation keeps gene 0 on (period %d, state %u)", per, s);
    }
    /* 2-cycle: gene 0 self-activates; gene 1 activated by gene 0 (+1) and
     * repressed by itself (-2). (1,1) -> (1,0) -> (1,1) ... */
    {
        uint32_t r1[2] = {3, 15}, r2[2] = {3, 12};
        indiv x = make(2, r1, r2);
        interaction_matrix(&x, 2, W);
        CHECK(W[0][0] == 1 && W[0][1] == 0 && W[1][0] == 1 && W[1][1] == -2, "oscillator matrix");
        int per = find_attractor(W, 2, 0x3u, &s);
        CHECK(per == 2, "oscillator period 2, got %d", per);
        CHECK(s == 0x3u || s == 0x1u, "oscillator state in cycle, got %u", s);
    }
    /* transient before a cycle: start from 00 in the oscillator -> fixed 00 */
    {
        uint32_t r1[2] = {3, 15}, r2[2] = {3, 12};
        indiv x = make(2, r1, r2);
        interaction_matrix(&x, 2, W);
        int per = find_attractor(W, 2, 0x0u, &s);
        CHECK(per == 1 && s == 0, "from 00 the oscillator is silent");
    }
    /* Brent result agrees with brute-force trajectory search on random networks */
    {
        gsl_rng *r = rng(7);
        params P = base_params(8);
        for (int t = 0; t < 2000; ++t) {
            indiv x;
            memset(&x, 0, sizeof x);
            for (int i = 0; i < P.n; ++i) {
                x.r1[i] = (uint32_t)gsl_rng_uniform_int(r, 1u << 6);
                x.r2[i] = (uint32_t)gsl_rng_uniform_int(r, 1u << 6);
            }
            interaction_matrix(&x, P.n, W);
            uint32_t traj[300];
            int len = 0, brute_period = -1;
            uint32_t st = P.init_state;
            while (brute_period < 0) {
                for (int k = 0; k < len; ++k)
                    if (traj[k] == st) { brute_period = len - k; break; }
                traj[len++] = st;
                st = develop_step(W, P.n, st);
            }
            int per = find_attractor(W, P.n, P.init_state, &s);
            CHECK(per == brute_period, "Brent period %d vs brute force %d", per, brute_period);
        }
        gsl_rng_free(r);
    }
}

static void test_fitness(void)
{
    params P = base_params(10);
    double lut[MAX_GENES + 1];
    fitness_table(&P, lut);
    CHECK(fabs(lut[0] - 1.0) < 1e-12, "lut[0] = 1");
    CHECK(fabs(lut[2] - exp(-4.0 / 5.0)) < 1e-12, "gaussian lut[2]");
    for (int d = 1; d <= 10; ++d) CHECK(lut[d] < lut[d - 1], "lut decreasing at %d", d);

    P.p = 0.5;
    fitness_table(&P, lut);
    CHECK(fabs(lut[2] - exp(-sqrt(2.0) / 5.0)) < 1e-12, "legacy sqrt landscape lut[2]");

    /* target and key genes */
    char err[256];
    params Q;
    params_default(&Q);
    Q.n = 6;
    strcpy(Q.target_str, "110000");
    Q.key_genes = 3;
    CHECK(params_validate(&Q, err, sizeof err) == 0, "validate: %s", err);
    CHECK(Q.target == 0x3u, "target bitstring is read gene 0 first");
    CHECK(phenotype_distance(0x3u, &Q) == 0, "optimum");
    CHECK(phenotype_distance(0x3u | 0x8u | 0x20u, &Q) == 0, "non-key genes ignored");
    CHECK(phenotype_distance(0x4u, &Q) == 3, "three key mismatches");

    /* cyclic attractor: min vs mean */
    {
        params C = base_params(2);
        C.target = 0x3u;       /* both genes on */
        double l[MAX_GENES + 1];
        fitness_table(&C, l);
        uint32_t r1[2] = {3, 15}, r2[2] = {3, 12};
        indiv x = make(2, r1, r2);
        evaluate(&x, &C, l);
        CHECK(x.period == 2, "cycle detected in evaluate");
        CHECK(x.dist == 1 && x.pheno == 0x1u, "worst state of the cycle is 10 (dist 1)");
        CHECK(fabs(x.fitness - l[1]) < 1e-12, "CYCLE_MIN fitness = worst state");
        C.cycle_fit = CYCLE_MEAN;
        evaluate(&x, &C, l);
        CHECK(fabs(x.fitness - 0.5 * (l[0] + l[1])) < 1e-12, "CYCLE_MEAN fitness = mean over cycle");
    }
}

static void test_mutation(void)
{
    params P = base_params(10);
    P.bits = 12;
    P.p_ctrl = 0.1;
    gsl_rng *r = rng(3);
    long ctrl = 0, total = 0, on = 0, off = 0;
    uint32_t mask = region_mask(P.bits);
    for (int t = 0; t < 200000; ++t) {
        indiv x;
        memset(&x, 0, sizeof x);
        for (int i = 0; i < P.n; ++i) { x.r1[i] = (uint32_t)gsl_rng_uniform_int(r, mask + 1); x.r2[i] = x.r1[i] ^ 0x55u; }
        indiv y = x;
        mutate(&y, &P, r, 1);
        int changed = 0;
        for (int i = 0; i < P.n; ++i) {
            uint32_t d1 = x.r1[i] ^ y.r1[i], d2 = x.r2[i] ^ y.r2[i];
            uint32_t d = d1 | d2;
            if (!d) continue;
            changed += __builtin_popcount(d1) + __builtin_popcount(d2);
            CHECK((y.r1[i] | y.r2[i]) <= mask, "mutation stays within region bits");
            if (d & 1u) {
                ++ctrl;
                if ((d1 & 1u) ? (y.r1[i] & 1u) : (y.r2[i] & 1u)) ++on; else ++off;
            }
        }
        CHECK(changed == 1, "exactly one bit flips per mutation (got %d)", changed);
        ++total;
    }
    double f = (double)ctrl / total;
    CHECK(fabs(f - 0.1) < 0.005, "control-bit fraction %.4f ~ p_ctrl 0.1", f);
    CHECK(on > 0.4 * ctrl && off > 0.4 * ctrl, "control flips are symmetric (on %ld off %ld)", on, off);
    gsl_rng_free(r);

    /* direct model flips phenotype bits only */
    params D = base_params(10);
    D.model = MODEL_DIRECT;
    gsl_rng *r2 = rng(4);
    indiv x;
    memset(&x, 0, sizeof x);
    mutate(&x, &D, r2, 1);
    CHECK(__builtin_popcount(x.pheno) == 1 && x.pheno < (1u << 10), "direct mutation flips one gene");
    gsl_rng_free(r2);
}

static void test_recombination(void)
{
    params P = base_params(10);
    gsl_rng *r = rng(5);
    indiv a, b, c;
    memset(&a, 0, sizeof a);
    memset(&b, 0, sizeof b);
    for (int i = 0; i < P.n; ++i) { a.r1[i] = 100 + i; a.r2[i] = 200 + i; b.r1[i] = 300 + i; b.r2[i] = 400 + i; }

    long from_a = 0, total = 0;
    for (int t = 0; t < 20000; ++t) {
        c = a;
        recombine(&c, &a, &b, &P, r);
        for (int i = 0; i < P.n; ++i) {
            int is_a = c.r1[i] == a.r1[i] && c.r2[i] == a.r2[i];
            int is_b = c.r1[i] == b.r1[i] && c.r2[i] == b.r2[i];
            CHECK(is_a || is_b, "free: gene %d inherited intact from one parent", i);
            from_a += is_a;
            ++total;
        }
    }
    CHECK(fabs((double)from_a / total - 0.5) < 0.01, "free recombination is 50/50");

    P.recomb_mode = RECOMB_CROSSOVER;
    int seen_k[MAX_GENES] = {0};
    for (int t = 0; t < 20000; ++t) {
        c = a;
        recombine(&c, &a, &b, &P, r);
        int k = 0;
        while (k < P.n && c.r1[k] == a.r1[k]) ++k;
        CHECK(k >= 1 && k <= P.n - 1, "crossover point in 1..n-1");
        for (int i = k; i < P.n; ++i) CHECK(c.r1[i] == b.r1[i] && c.r2[i] == b.r2[i], "suffix from b");
        seen_k[k]++;
    }
    for (int k = 1; k < P.n; ++k) CHECK(seen_k[k] > 0, "crossover point %d occurs", k);
    gsl_rng_free(r);
}

static void test_selection(void)
{
    params P = base_params(4);
    P.mu = 0;
    double lut[MAX_GENES + 1];
    fitness_table(&P, lut);
    gsl_rng *r = rng(9);

    population par = {4, calloc(4, sizeof(indiv))};
    population ch = {40000, calloc(40000, sizeof(indiv))};
    double cum[4];
    /* fitness 1,2,3,4 -> expected parent frequencies 0.1..0.4 (set directly) */
    for (int i = 0; i < 4; ++i) par.ind[i].fitness = i + 1;
    reproduce(&par, &ch, &P, 1, r, lut, cum);
    long cnt[4] = {0};
    for (int c = 0; c < ch.N; ++c) {
        CHECK(ch.ind[c].parent1 >= 0 && ch.ind[c].parent1 < 4 && ch.ind[c].parent2 == -1, "valid parent");
        cnt[ch.ind[c].parent1]++;
    }
    for (int i = 0; i < 4; ++i)
        CHECK(fabs(cnt[i] / 40000.0 - (i + 1) / 10.0) < 0.01, "parent %d frequency %.3f", i, cnt[i] / 40000.0);

    /* neutral: uniform */
    memset(cnt, 0, sizeof cnt);
    reproduce(&par, &ch, &P, 0, r, lut, cum);
    for (int c = 0; c < ch.N; ++c) cnt[ch.ind[c].parent1]++;
    for (int i = 0; i < 4; ++i) CHECK(fabs(cnt[i] / 40000.0 - 0.25) < 0.01, "neutral parent %d", i);

    /* zero-fitness individuals are never chosen */
    par.ind[0].fitness = 0; par.ind[1].fitness = 0; par.ind[2].fitness = 0; par.ind[3].fitness = 1;
    reproduce(&par, &ch, &P, 1, r, lut, cum);
    int ok = 1;
    for (int c = 0; c < ch.N; ++c) ok &= ch.ind[c].parent1 == 3;
    CHECK(ok, "only the fit parent reproduces");

    /* population size change: more children than parents */
    population big = {100, calloc(100, sizeof(indiv))};
    reproduce(&par, &big, &P, 0, r, lut, cum);
    ok = 1;
    for (int c = 0; c < big.N; ++c) ok &= big.ind[c].parent1 >= 0 && big.ind[c].parent1 < 4;
    CHECK(ok, "growth draws parents only from the previous generation");

    free(par.ind); free(ch.ind); free(big.ind);
    gsl_rng_free(r);
}

static void test_genotype_count(void)
{
    params P = base_params(3);
    population pop = {6, calloc(6, sizeof(indiv))};
    for (int i = 0; i < 6; ++i) { pop.ind[i].r1[0] = (uint32_t)(i % 3); pop.ind[i].r2[2] = 7; }
    CHECK(count_genotypes(&pop, &P) == 3, "3 distinct genotypes");
    /* concatenation ambiguity of the legacy hash (1,11 vs 11,1) must not merge */
    pop.ind[0].r1[0] = 1; pop.ind[0].r1[1] = 11;
    pop.ind[1].r1[0] = 11; pop.ind[1].r1[1] = 1;
    CHECK(count_genotypes(&pop, &P) == 5, "exact comparison, got %d", count_genotypes(&pop, &P));
    free(pop.ind);
}

static char *run_to_string(params *P)
{
    char *buf = NULL;
    size_t len = 0;
    char err[256];
    FILE *f = open_memstream(&buf, &len);
    long last = run_simulation(P, &(outputs){.stats = f}, err, sizeof err);
    fclose(f);
    if (last < 0) { fprintf(stderr, "run failed: %s\n", err); exit(1); }
    return buf;
}

static void test_reproducibility(void)
{
    params P = base_params(8);
    P.N = 200; P.generations = 200; P.mu = 0.2; P.recomb = 0.3; P.rob_mutations = 2;
    P.freq = 20; P.seed = 99;
    P.n_events = 1; P.events[0].generation = 50; P.events[0].size = 300;
    char *a = run_to_string(&P);
    char *b = run_to_string(&P);
    CHECK(strcmp(a, b) == 0, "same seed -> identical output");
    P.seed = 100;
    char *c = run_to_string(&P);
    CHECK(strcmp(a, c) != 0, "different seed -> different output");

    /* robustness probing must not change the trajectory */
    P.seed = 99; P.rob_mutations = 0;
    char *d = run_to_string(&P);
    /* compare the mean_fitness column (4th) line by line */
    char *sa, *sd, *la = strtok_r(a, "\n", &sa), *ld = strtok_r(d, "\n", &sd);
    int same = 1;
    while (la && ld) {
        double fa, fd; long ga, gd; int na, nd, xa, xd;
        if (sscanf(la, "%ld %d %d %lf", &ga, &na, &xa, &fa) == 4 && sscanf(ld, "%ld %d %d %lf", &gd, &nd, &xd, &fd) == 4)
            same &= (ga == gd && na == nd && fa == fd);
        la = strtok_r(NULL, "\n", &sa); ld = strtok_r(NULL, "\n", &sd);
    }
    CHECK(same, "robustness probes do not alter evolution");
    free(a); free(b); free(c); free(d);
}

static void test_population_events(void)
{
    params P = base_params(6);
    P.N = 50; P.generations = 30; P.freq = 1; P.seed = 1; P.selection = 1;
    P.n_events = 2;
    P.events[0].generation = 10; P.events[0].size = 120;
    P.events[1].generation = 21; P.events[1].size = 7;
    char *s = run_to_string(&P);
    char *save, *line = strtok_r(s, "\n", &save);
    int ok = 1;
    line = strtok_r(NULL, "\n", &save);   /* skip header */
    while (line) {
        long g; int N, sel; double mf;
        sscanf(line, "%ld %d %d %lf", &g, &N, &sel, &mf);
        int expect = g < 10 ? 50 : g < 21 ? 120 : 7;
        ok &= (N == expect) && mf >= 0 && mf <= 1.0 + 1e-12;
        line = strtok_r(NULL, "\n", &save);
    }
    CHECK(ok, "population size follows -eN events; mean fitness stays in [0,1]");
    free(s);
}

static void test_direct_reaches_target(void)
{
    params P = base_params(10);
    P.model = MODEL_DIRECT;
    P.N = 200; P.generations = 5000; P.mu = 0.05; P.seed = 4; P.freq = 1;
    P.target_fitness = 0.9;
    char err[256];
    FILE *f = fopen("/dev/null", "w");
    long last = run_simulation(&P, &(outputs){.stats = f}, err, sizeof err);
    fclose(f);
    CHECK(last > 0 && last < 5000, "direct model reaches target fitness (stopped at %ld)", last);
}


static void test_neighbourhood(void)
{
    double lut[MAX_GENES + 1], b, nt, w;

    /* direct model, 10 genes: d mismatches -> d/n beneficial, rest deleterious */
    params D = base_params(10);
    D.model = MODEL_DIRECT;
    fitness_table(&D, lut);
    indiv x;
    memset(&x, 0, sizeof x);
    x.pheno = 0x3FFu & ~0x7u;            /* 3 genes wrong */
    evaluate(&x, &D, lut);
    neighbourhood(&x, &D, lut, &b, &nt, &w, NULL);
    CHECK(fabs(b - 0.3) < 1e-12 && fabs(w - 0.7) < 1e-12 && nt == 0.0, "direct: 3/10 beneficial (%g %g %g)", b, nt, w);
    double mf;
    neighbourhood(&x, &D, lut, &b, &nt, &w, &mf);
    CHECK(fabs(mf - (0.3 * lut[2] + 0.7 * lut[4])) < 1e-12, "direct: mean mutant fitness (%g)", mf);

    /* non-key genes are neutral */
    D.key_genes = 4;
    fitness_table(&D, lut);
    x.pheno = 0xFu;                      /* key genes all right */
    evaluate(&x, &D, lut);
    neighbourhood(&x, &D, lut, &b, &nt, &w, NULL);
    CHECK(fabs(nt - 0.6) < 1e-12 && fabs(w - 0.4) < 1e-12 && b == 0.0, "direct: 6 non-key genes neutral");

    /* GRN: probabilities sum to one; an empty network has only neutral and
     * control-bit-dependent mutants */
    params G = base_params(6);
    G.p_ctrl = 0.1;
    fitness_table(&G, lut);
    gsl_rng *r = rng(21);
    for (int t = 0; t < 200; ++t) {
        indiv y;
        memset(&y, 0, sizeof y);
        for (int i = 0; i < G.n; ++i) {
            y.r1[i] = (uint32_t)gsl_rng_uniform_int(r, region_mask(G.bits) + 1u);
            y.r2[i] = (uint32_t)gsl_rng_uniform_int(r, region_mask(G.bits) + 1u);
        }
        evaluate(&y, &G, lut);
        neighbourhood(&y, &G, lut, &b, &nt, &w, NULL);
        CHECK(fabs(b + nt + w - 1.0) < 1e-9, "GRN neighbourhood probabilities sum to 1 (%g)", b + nt + w);
    }
    gsl_rng_free(r);
    indiv e;
    memset(&e, 0, sizeof e);             /* all regions 0: nothing can switch a gene on */
    evaluate(&e, &G, lut);
    neighbourhood(&e, &G, lut, &b, &nt, &w, NULL);
    CHECK(fabs(nt - 1.0) < 1e-12, "empty network: every single mutant is neutral (%g)", nt);
}

/* parses column `col` (0-based) of every data line of a stats table */
static int column(char *tsv, int col, double *out, int max)
{
    int k = 0;
    char *save, *line = strtok_r(tsv, "\n", &save);
    line = strtok_r(NULL, "\n", &save);          /* header */
    while (line && k < max) {
        char *s2, *f = strtok_r(line, "\t", &s2);
        for (int c = 0; c < col && f; ++c) f = strtok_r(NULL, "\t", &s2);
        out[k++] = (f && strcmp(f, "NA")) ? atof(f) : NAN;
        line = strtok_r(NULL, "\n", &save);
    }
    return k;
}

static void test_parent_offspring(void)
{
    /* no mutation, no recombination: offspring fitness == parent fitness,
     * so the regression slope is exactly 1 */
    params P = base_params(8);
    P.N = 300; P.generations = 5; P.freq = 1; P.mu = 0.0; P.seed = 8;
    P.init_max = 63;                     /* sparse random networks, variable fitness */
    char *s = run_to_string(&P);
    double v[16];
    char *copy = strdup(s);
    int k = column(copy, 17, v, 16);     /* po_slope */
    CHECK(k == 6 && isnan(v[0]), "po_slope is NA at generation 0");
    for (int i = 1; i < k; ++i) CHECK(fabs(v[i] - 1.0) < 1e-9, "clonal slope = 1 (gen %d: %g)", i, v[i]);
    free(copy);
    copy = strdup(s);
    column(copy, 29, v, 16);             /* po_slope_clonal */
    for (int i = 1; i < k; ++i) CHECK(fabs(v[i] - 1.0) < 1e-9, "po_slope_clonal = 1 (gen %d: %g)", i, v[i]);
    free(copy);
    copy = strdup(s);
    column(copy, 31, v, 16);             /* trans_loss */
    for (int i = 1; i < k; ++i) CHECK(fabs(v[i]) < 1e-9, "no transmission loss without mutation (%g)", v[i]);
    free(copy);
    /* Result 2a holds exactly here: mean(t+1) - mean(t) = sel_diff(t+1) up to sampling */
    copy = strdup(s);
    double mf[16], sd2[16];
    column(copy, 3, mf, 16);
    free(copy);
    copy = strdup(s);
    column(copy, 30, sd2, 16);           /* sel_diff */
    for (int i = 1; i < k; ++i)
        CHECK(fabs((mf[i] - mf[i - 1]) - sd2[i]) < 0.02, "response = selection differential (%g vs %g)",
              mf[i] - mf[i - 1], sd2[i]);
    free(copy);
    copy = strdup(s);
    column(copy, 16, v, 16);             /* frac_recombinant */
    for (int i = 1; i < k; ++i) CHECK(v[i] == 0.0, "no recombinants without -recomb");
    free(copy);
    free(s);

    /* with recombination: recombinant fraction ~ recomb rate */
    P.recomb = 0.5; P.generations = 3; P.N = 4000;
    s = run_to_string(&P);
    copy = strdup(s);
    k = column(copy, 16, v, 16);
    for (int i = 1; i < k; ++i) CHECK(fabs(v[i] - 0.5) < 0.04, "recombinant fraction ~0.5 (%g)", v[i]);
    free(copy);
    free(s);
}

static void test_neighbourhood2(void)
{
    /* direct model: a mutation flips one of n genes uniformly, so the
     * double-mutant probabilities are exact sums over the n*n ordered pairs */
    double lut[MAX_GENES + 1];
    gsl_rng *r = rng(17);
    params D = base_params(8);
    D.model = MODEL_DIRECT;
    D.key_genes = 5;
    fitness_table(&D, lut);
    uint32_t starts[] = {0x0u, 0x5u, D.target ^ 0x3u, D.target ^ 0x81u};
    for (int s = 0; s < 4; ++s) {
        indiv x;
        memset(&x, 0, sizeof x);
        x.pheno = starts[s];
        evaluate(&x, &D, lut);
        double eb = 0, es = 0;
        for (int i = 0; i < D.n; ++i)
            for (int j = 0; j < D.n; ++j) {
                indiv a = x, b;
                a.pheno ^= 1u << i;
                evaluate(&a, &D, lut);
                b = a;
                b.pheno ^= 1u << j;
                evaluate(&b, &D, lut);
                if (b.fitness > x.fitness * (1 + 1e-12)) {
                    eb += 1.0 / (D.n * D.n);
                    if (fabs(a.fitness - x.fitness) <= 1e-12 * x.fitness) es += 1.0 / (D.n * D.n);
                }
            }
        double ob, os;
        long M = 400000;
        neighbourhood2(&x, &D, lut, M, r, &ob, &os);
        double se = sqrt(0.25 / M);
        CHECK(fabs(ob - eb) < 5 * se, "neigh2_better %g vs exact %g (start %d)", ob, eb, s);
        CHECK(fabs(os - es) < 5 * se, "neigh2_staged %g vs exact %g (start %d)", os, es, s);
        CHECK(os <= ob, "staged routes are a subset of better double mutants");
    }
    gsl_rng_free(r);
}

static void test_neutral_walk(void)
{
    double lut[MAX_GENES + 1];
    gsl_rng *r = rng(5);

    /* direct model with 4 key genes of 10: the walk may only move the 6
     * non-key genes, and must keep the key genes and the fitness */
    params D = base_params(10);
    D.model = MODEL_DIRECT;
    D.key_genes = 4;
    fitness_table(&D, lut);
    indiv x;
    memset(&x, 0, sizeof x);
    x.pheno = 0x5u;                      /* 2 key genes wrong */
    evaluate(&x, &D, lut);
    int moved = 0;
    for (int t = 0; t < 100; ++t) {
        indiv y = x;
        neutral_walk(&y, &D, lut, 50, r);
        CHECK(y.fitness == x.fitness, "neutral walk keeps fitness");
        CHECK((y.pheno & 0xFu) == 0x5u, "neutral walk never changes key genes");
        if (y.pheno != x.pheno) ++moved;
    }
    CHECK(moved > 90, "neutral walk moves along non-key genes (%d/100)", moved);

    /* GRN: fitness is preserved for random networks */
    params G = base_params(6);
    fitness_table(&G, lut);
    for (int t = 0; t < 100; ++t) {
        indiv y;
        memset(&y, 0, sizeof y);
        for (int i = 0; i < G.n; ++i) {
            y.r1[i] = (uint32_t)gsl_rng_uniform_int(r, region_mask(G.bits) + 1u);
            y.r2[i] = (uint32_t)gsl_rng_uniform_int(r, region_mask(G.bits) + 1u);
        }
        evaluate(&y, &G, lut);
        indiv z = y;
        neutral_walk(&z, &G, lut, 200, r);
        CHECK(fabs(z.fitness - y.fitness) < 1e-12, "GRN neutral walk keeps fitness");
    }
    gsl_rng_free(r);
}

static void test_shift_target(void)
{
    params P = base_params(10);
    P.key_genes = 6;
    gsl_rng *r = rng(9);
    for (int t = 0; t < 1000; ++t) {
        uint32_t before = P.target;
        int k = 1 + t % 6;
        shift_target(&P, k, r);
        uint32_t diff = before ^ P.target;
        CHECK(__builtin_popcount(diff) == k, "shift flips exactly k genes");
        CHECK((diff & ~0x3Fu) == 0, "shift never touches non-key genes");
    }
    gsl_rng_free(r);
}

static void test_adjacency_ratio(void)
{
    /* gene j's product has binding bit j+1; gene i's cis region binds the
     * products of its chromosome neighbours only -> ratio = n/2 */
    int n = 6;
    indiv x;
    memset(&x, 0, sizeof x);
    for (int j = 0; j < n; ++j) x.r2[j] = (1u << (j + 1)) | 1u;
    for (int i = 0; i < n; ++i) {
        x.r1[i] = 1u;
        if (i > 0) x.r1[i] |= 1u << i;          /* neighbour i-1 */
        if (i < n - 1) x.r1[i] |= 1u << (i + 2); /* neighbour i+1 */
    }
    double a = adjacency_ratio(&x, n);
    CHECK(fabs(a - n / 2.0) < 1e-12, "adjacent-only network: ratio n/2 (%g)", a);

    /* everyone binds everyone equally -> 1 */
    for (int i = 0; i < n; ++i) { x.r1[i] = 0xFFu; x.r2[i] = 0xFFu; }
    a = adjacency_ratio(&x, n);
    CHECK(fabs(a - 1.0) < 1e-12, "uniform network: ratio 1 (%g)", a);

    memset(&x, 0, sizeof x);
    CHECK(isnan(adjacency_ratio(&x, n)), "empty network: NaN");
}

static void test_pedigree(void)
{
    /* generation 0: fitness 1,2,3. generation 1: child0 <- 0, child1 <- (0,2),
     * child2 <- 0. Contributions: 2.5, 0, 0.5. */
    pedigree pd;
    CHECK(pedigree_init(&pd, 1, 3, 0) == 0, "pedigree init");
    indiv g0[3], g1[3];
    memset(g0, 0, sizeof g0);
    memset(g1, 0, sizeof g1);
    for (int i = 0; i < 3; ++i) { g0[i].fitness = i + 1; g0[i].parent1 = g0[i].parent2 = -1; }
    g1[0].parent1 = 0; g1[0].parent2 = -1;
    g1[1].parent1 = 0; g1[1].parent2 = 2;
    g1[2].parent1 = 0; g1[2].parent2 = -1;
    population p0 = {3, g0}, p1 = {3, g1};
    gen_stats st;
    pedigree_record(&pd, &p0);
    pedigree_stats(&pd, &st);
    CHECK(isnan(st.lin_cor), "lineage NA before K+1 generations");
    pedigree_record(&pd, &p1);
    pedigree_stats(&pd, &st);
    CHECK(fabs(st.lin_frac - 2.0 / 3.0) < 1e-12, "lineage_frac 2/3 (%g)", st.lin_frac);
    CHECK(fabs(st.lin_cor - (-(2.0 / 3.0) / sqrt((2.0 / 3.0) * (3.5 / 3.0)))) < 1e-12, "lineage_cor (%g)", st.lin_cor);
    CHECK(fabs(st.lin_slope - (-2.0)) < 1e-12, "lineage_slope -2 (%g)", st.lin_slope);

    /* a third generation, all clones of child 1: K=1 now looks at g1 -> g2
     * and the oldest generation has been overwritten in the ring */
    indiv g2[3];
    memset(g2, 0, sizeof g2);
    for (int i = 0; i < 3; ++i) { g2[i].parent1 = 1; g2[i].parent2 = -1; g1[i].fitness = 1.0 + i; }
    population p2 = {3, g2};
    pd.filled = 0;                       /* re-record g1 with fitness */
    pedigree_record(&pd, &p1);
    pedigree_record(&pd, &p2);
    pedigree_stats(&pd, &st);
    CHECK(fabs(st.lin_frac - 1.0 / 3.0) < 1e-12 && fabs(st.lin_cor) < 1e-12, "all descend from the middle individual");
    pedigree_free(&pd);

    /* K = 2 through a chain: g0 -> g1 -> g2 above gives contributions of g0:
     * g2 all from g1[1] whose parents are 0 and 2 -> 1.5, 0, 1.5 */
    CHECK(pedigree_init(&pd, 2, 3, 0) == 0, "pedigree init K=2");
    pedigree_record(&pd, &p0);
    pedigree_record(&pd, &p1);
    pedigree_record(&pd, &p2);
    pedigree_stats(&pd, &st);
    CHECK(fabs(st.lin_frac - 2.0 / 3.0) < 1e-12, "K=2 lineage_frac (%g)", st.lin_frac);
    CHECK(fabs(st.lin_cor) < 1e-12, "K=2: contributions 1.5,0,1.5 uncorrelated with 1,2,3 (%g)", st.lin_cor);
    pedigree_free(&pd);
}

static void test_transmission(void)
{
    /* offspring_distribution must agree with reproduce(), which is what it
     * describes: compare its selection-weighted average over parents with the
     * class distribution of a large offspring generation */
    for (int mode = 0; mode < 3; ++mode) {
        params P = base_params(6);
        P.mu = 0.6; P.recomb = mode == 0 ? 0.0 : 0.7;
        P.recomb_mode = mode == 2 ? RECOMB_CROSSOVER : RECOMB_FREE;
        double lut[MAX_GENES + 1], cum[40], h[MAX_GENES + 1];
        fitness_table(&P, lut);
        gsl_rng *r = rng(71 + mode);
        population par = {40, calloc(40, sizeof(indiv))}, ch = {200000, calloc(200000, sizeof(indiv))};
        for (int i = 0; i < par.N; ++i) {
            for (int g = 0; g < P.n; ++g) {
                par.ind[i].r1[g] = (uint32_t)gsl_rng_uniform_int(r, region_mask(P.bits) + 1u);
                par.ind[i].r2[g] = (uint32_t)gsl_rng_uniform_int(r, region_mask(P.bits) + 1u);
            }
            evaluate(&par.ind[i], &P, lut);
        }
        reproduce(&par, &ch, &P, 1, r, lut, cum);
        double obs[MAX_GENES + 1] = {0}, ex[MAX_GENES + 1] = {0};
        for (int i = 0; i < ch.N; ++i) obs[ch.ind[i].dist] += 1.0 / ch.N;
        for (int i = 0; i < par.N; ++i) {
            double m = offspring_distribution(par.ind, cum, par.N, i, 5000, &P, lut, r, h);
            double sum = 0, mean = 0;
            for (int d = 0; d <= P.key_genes; ++d) {
                sum += h[d]; mean += h[d] * lut[d];
                ex[d] += h[d] * par.ind[i].fitness / cum[par.N - 1];
            }
            CHECK(fabs(sum - 1) < 1e-9 && fabs(mean - m) < 1e-9, "offspring histogram is consistent");
        }
        for (int d = 0; d <= P.key_genes; ++d)
            CHECK(fabs(obs[d] - ex[d]) < 0.008, "mode %d class %d: reproduce %g, predicted %g", mode, d, obs[d], ex[d]);

        /* transition counts: every offspring once (clonal) or twice (recombinant) */
        trans_counts tc;
        memset(&tc, 0, sizeof tc);
        count_transitions(&tc, &ch, &par);
        long long nc = 0, nr = 0, oc = 0, two = 0;
        for (int a = 0; a <= P.key_genes; ++a) {
            oc += tc.occupancy[a];
            for (int b = 0; b <= P.key_genes; ++b) { nc += tc.clonal[a][b]; nr += tc.recomb[a][b]; }
        }
        for (int i = 0; i < ch.N; ++i) two += ch.ind[i].parent2 >= 0;
        CHECK(oc == par.N && nr == 2 * two && nc == ch.N - two, "transition totals");
        free(par.ind); free(ch.ind);
        gsl_rng_free(r);
    }

    /* the same, parent by parent: the aggregate above cannot see an error that
     * moves offspring between parents (e.g. a focal parent always placed first
     * in crossover). Each parent's realised offspring, a recombinant counting
     * half for each parent, must match its own predicted distribution. */
    for (int mode = 0; mode < 3; ++mode) {
        params P = base_params(6);
        P.bits = 4; P.target = 0x2B; P.s = 3; P.p = 1; P.mu = 1.5; P.p_ctrl = 0.05;
        P.recomb = mode == 0 ? 0.0 : 0.7;
        P.recomb_mode = mode == 2 ? RECOMB_CROSSOVER : RECOMB_FREE;
        enum { NP = 8, NC = 400000, NS = 200000 };
        double lut[MAX_GENES + 1], cum[NP], h[MAX_GENES + 1];
        fitness_table(&P, lut);
        gsl_rng *r = rng(99 + mode);
        population par = {NP, calloc(NP, sizeof(indiv))}, ch = {NC, calloc(NC, sizeof(indiv))};
        for (int i = 0; i < NP; ++i) {
            for (int g = 0; g < P.n; ++g) {
                par.ind[i].r1[g] = (uint32_t)gsl_rng_uniform_int(r, 16);
                par.ind[i].r2[g] = (uint32_t)gsl_rng_uniform_int(r, 16);
            }
            evaluate(&par.ind[i], &P, lut);
        }
        reproduce(&par, &ch, &P, 1, r, lut, cum);
        static double obs[NP][MAX_GENES + 1];
        double wt[NP] = {0};
        memset(obs, 0, sizeof obs);
        for (int c = 0; c < NC; ++c) {
            const indiv *x = &ch.ind[c];
            double share = x->parent2 < 0 ? 1.0 : 0.5;
            obs[x->parent1][x->dist] += share; wt[x->parent1] += share;
            if (x->parent2 >= 0) { obs[x->parent2][x->dist] += share; wt[x->parent2] += share; }
        }
        double maxz = 0;
        for (int i = 0; i < NP; ++i) {
            if (wt[i] < 1000) continue;
            offspring_distribution(par.ind, cum, NP, i, NS, &P, lut, r, h);
            for (int d = 0; d <= P.key_genes; ++d) {
                if (h[d] < 0.002) continue;
                /* recombinant half-weights inflate the variance by at most 2 */
                double se = sqrt(2 * h[d] * (1 - h[d]) * (1 / wt[i] + 1.0 / NS));
                double z = fabs(obs[i][d] / wt[i] - h[d]) / se;
                if (z > maxz) maxz = z;
            }
        }
        CHECK(maxz < 5, "mode %d: per-parent offspring classes off by %.1f standard errors", mode, maxz);
        free(par.ind); free(ch.ind);
        gsl_rng_free(r);
    }

    /* contributions at any lag sum to the population size; lag 0 is all ones */
    params P = base_params(6);
    P.N = 60; P.recomb = 0.5; P.mu = 0.3;
    double lut[MAX_GENES + 1], cum[60];
    char err[256];
    fitness_table(&P, lut);
    gsl_rng *r = rng(5);
    population a, b;
    if (init_population(&a, &P, r, err, sizeof err)) exit(1);
    b.N = 60; b.ind = calloc(60, sizeof(indiv));
    for (int i = 0; i < 60; ++i) evaluate(&a.ind[i], &P, lut);
    pedigree pd;
    pedigree_init(&pd, 4, 60, 1);
    pedigree_record(&pd, &a);
    CHECK(pedigree_contributions(&pd, 1, 1) == NULL, "no contributions before they exist");
    int direct[60] = {0};
    for (int g = 1; g <= 7; ++g) {
        reproduce(&a, &b, &P, 1, r, lut, cum);
        population t = a; a = b; b = t;
        pedigree_record(&pd, &a);
        if (g == 4)   /* twice the lag-1 contribution of generation 3, counted directly */
            for (int i = 0; i < 60; ++i) {
                ++direct[a.ind[i].parent1];
                ++direct[a.ind[i].parent2 >= 0 ? a.ind[i].parent2 : a.ind[i].parent1];
            }
    }
    for (int lag = 0; lag <= 4; ++lag) {
        const double *c = pedigree_contributions(&pd, 4, lag);
        double sum = 0;
        for (int i = 0; i < 60; ++i) { sum += c[i]; if (lag == 0) CHECK(c[i] == 1.0, "lag 0"); }
        CHECK(fabs(sum - 60) < 1e-9, "contributions at lag %d sum to N (%g)", lag, sum);
        if (lag == 1)
            for (int i = 0; i < 60; ++i)
                CHECK(fabs(2 * c[i] - direct[i]) < 1e-12, "cohort 3, lag 1: individual %d", i);
    }
    pedigree_free(&pd);
    free(a.ind); free(b.ind);
    gsl_rng_free(r);
}

static void test_environment_and_lineage_run(void)
{
    /* changing environment: the target column changes exactly at shifts */
    params P = base_params(8);
    P.model = MODEL_DIRECT;
    P.N = 200; P.generations = 40; P.freq = 1; P.mu = 0.5; P.seed = 3;
    P.shift_every = 10; P.shift_start = 10; P.shift_genes = 2;
    P.lineage = 5;
    char *s = run_to_string(&P);
    /* compare the last field of consecutive data lines */
    char *copy = strdup(s), *save, *line = strtok_r(copy, "\n", &save);
    line = strtok_r(NULL, "\n", &save);
    char prev[MAX_GENES + 1] = "";
    int g = 0, changes = 0, bad_change = 0;
    while (line) {
        const char *t = strrchr(line, '\t') + 1;
        if (prev[0] && strcmp(prev, t)) {
            ++changes;
            if (g % 10 != 0) ++bad_change;
            int diff = 0;
            for (int i = 0; i < 8; ++i) diff += prev[i] != t[i];
            CHECK(diff == 2, "a shift flips 2 genes (%d)", diff);
        }
        strcpy(prev, t);
        ++g;
        line = strtok_r(NULL, "\n", &save);
    }
    CHECK(changes == 4 && bad_change == 0, "4 shifts at generations 10,20,30,40 (%d, %d off)", changes, bad_change);
    free(copy);

    /* lineage columns: NA for the first K generations, then defined */
    double v[64];
    copy = strdup(s);
    int k = column(copy, 25, v, 64);      /* lineage_cor */
    CHECK(k == 41, "41 stats lines (%d)", k);
    for (int i = 0; i < 5; ++i) CHECK(isnan(v[i]), "lineage_cor NA at generation %d", i);
    int pos = 0;
    /* generation 0 is clonal (no fitness variance), so the cohort of
     * generation 0 seen at generation 5 has no defined correlation */
    for (int i = 6; i < k; ++i) { CHECK(!isnan(v[i]), "lineage_cor defined at %d", i); if (v[i] > 0) ++pos; }
    CHECK(pos > 25, "under selection fitter ancestors leave more descendants (%d/35 positive)", pos);
    free(copy);
    free(s);
}

int main(void)
{
    test_interaction();
    test_development();
    test_fitness();
    test_mutation();
    test_recombination();
    test_selection();
    test_genotype_count();
    test_reproducibility();
    test_population_events();
    test_direct_reaches_target();
    test_neighbourhood();
    test_parent_offspring();
    test_neutral_walk();
    test_neighbourhood2();
    test_shift_target();
    test_adjacency_ratio();
    test_pedigree();
    test_transmission();
    test_environment_and_lineage_run();
    printf("%d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
