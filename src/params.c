#include <stdlib.h>
#include <string.h>
#include <errno.h>
#include <time.h>
#include <unistd.h>
#include "evonet.h"

void params_default(params *P)
{
    memset(P, 0, sizeof *P);
    P->model = MODEL_GRN;
    P->n = 10;
    P->bits = 30;
    P->cycle_fit = CYCLE_MIN;
    P->N = 1000;
    P->generations = 1000;
    P->selection = 1;
    P->switch_gen = -1;
    P->trans_from = -1;
    P->mu = 0.01;
    P->p_ctrl = 0.01;
    P->recomb = 0.0;
    P->recomb_mode = RECOMB_FREE;
    P->s = 5.0;
    P->p = 2.0;
    P->key_genes = -1;              /* resolved to n */
    P->init = INIT_RANDOM;
    P->init_min = 0;
    P->init_max = 0xFFFFFFFFu;      /* resolved to the full region range */
    P->target_fitness = -1.0;
    P->extra_gens = 0;
    P->freq = 10;
    P->dump_freq = 0;
    P->rob_mutations = 0;
    strcpy(P->out_prefix, "evonet");
    P->seed = (unsigned long)time(NULL) ^ ((unsigned long)getpid() << 16);
    P->target_ones = -1;
    P->shift_start = -1;            /* resolved to shift_every */
}

void print_usage(FILE *f)
{
    fprintf(f,
"evonet " EVONET_VERSION " - forward simulation of gene regulatory network evolution\n"
"\n"
"Usage: evonet [options]\n"
"\n"
"Model\n"
"  -model grn|direct      genotype-phenotype map (default grn). 'direct': the\n"
"                         genotype is the phenotype, for comparison runs\n"
"  -n INT                 number of genes, 1..%d (default 10)\n"
"  -bits INT              bits per regulatory region incl. control bit, 2..%d (default 30)\n"
"  -init_state BITS       developmental starting state, gene 0 first (default all 1)\n"
"  -cycle min|mean        fitness of a cyclic attractor: worst state or mean (default min)\n"
"\n"
"Population and selection\n"
"  -N INT                 population size (default 1000)\n"
"  -generations INT       maximum number of generations (default 1000)\n"
"  -selection 0|1         1 = fitness-proportional, 0 = neutral (default 1)\n"
"  -switch GEN            toggle selection/neutrality at generation GEN\n"
"  -eN GEN SIZE           population size becomes SIZE from generation GEN (repeatable)\n"
"  -s FLOAT               fitness f(d) = exp(-d^p / s) (default s = 5)\n"
"  -p FLOAT               exponent p (default 2; the legacy code effectively used 0.5)\n"
"  -target BITS           optimal phenotype, gene 0 first (default all 1)\n"
"  -target_ones K         optimal phenotype: genes 0..K-1 on, the rest off\n"
"  -key_genes K           only genes 0..K-1 are under selection (default n)\n"
"  -shift T K             changing environment: every T generations flip K random\n"
"                         key genes of the target (default: constant environment)\n"
"  -shift_start G         generation of the first shift (default T)\n"
"\n"
"Mutation and recombination\n"
"  -mu FLOAT              mean (Poisson) number of mutations per offspring (default 0.01)\n"
"  -p_ctrl FLOAT          probability a mutation hits a control bit (default 0.01)\n"
"  -recomb FLOAT          probability an offspring has two parents (default 0)\n"
"  -recomb_mode free|crossover  gene-level free recombination or one crossover (default free)\n"
"\n"
"Initial population\n"
"  -init random|clonal    random R1/R2 per individual, or one random genotype for all\n"
"  -init_range MIN MAX    range of random R1/R2 values (default: whole region)\n"
"  -init_file FILE        read genotypes: one individual per line, R1[0..n-1] R2[0..n-1]\n"
"  -init_pheno BITS       starting phenotype for -model direct (default all 0)\n"
"\n"
"Stopping and output\n"
"  -target_fitness X      stop once mean fitness >= X ...\n"
"  -extra_gens K          ... plus K more generations (default 0)\n"
"  -freq INT              write statistics every INT generations (default 10)\n"
"  -dump_freq INT         write the whole population every INT generations (default never)\n"
"  -rob K                 robustness probe with K mutations per individual at each stats line\n"
"  -neigh K               score the whole single-mutant neighbourhood of K random individuals\n"
"                         (K >= N: everyone) at each stats line\n"
"  -null_walk L           with -neigh: also score each sampled genotype after a neutral\n"
"                         walk of L proposals (null for genotypes of the same fitness)\n"
"  -neigh2 M              with -neigh: also score M random double mutants of each sampled\n"
"                         genotype (and of its -null_walk end point): neigh2_* columns\n"
"  -lineage K             pedigree contributions of generation g-K to generation g,\n"
"                         against their fitness (lineage_* columns)\n"
"  -lineage_out M         with -lineage: PREFIX.lineage.tsv, one line per ancestor with its\n"
"                         neighbourhood, M simulated offspring, and contributions at several lags\n"
"  -trans G               PREFIX.trans.tsv: parent-to-offspring fitness-class counts over all\n"
"                         generations >= G\n"
"  -out PREFIX            output prefix (default 'evonet'): PREFIX.stats.tsv, PREFIX.pop.tsv,\n"
"                         PREFIX.info.txt\n"
"  -seed INT              random seed (default from time and pid; always recorded)\n"
"  -v                     progress on stderr\n"
"  -h, --help             this help\n",
    MAX_GENES, MAX_BITS);
}

static int need(int i, int argc, int k, const char *flag, char *err, size_t errlen)
{
    if (i + k >= argc) {
        snprintf(err, errlen, "option %s needs %d value(s)", flag, k);
        return -1;
    }
    return 0;
}

static int to_long(const char *s, long *out)
{
    char *end;
    errno = 0;
    long v = strtol(s, &end, 10);
    if (end == s || *end || errno) return -1;
    *out = v;
    return 0;
}

static int to_double(const char *s, double *out)
{
    char *end;
    errno = 0;
    double v = strtod(s, &end);
    if (end == s || *end || errno) return -1;
    *out = v;
    return 0;
}

#define BAD(flag, val) do { snprintf(err, errlen, "bad value '%s' for %s", val, flag); return -1; } while (0)

int params_parse(params *P, int argc, char **argv, char *err, size_t errlen)
{
    for (int i = 1; i < argc; ++i) {
        const char *a = argv[i];
        long l; double d;

        if (!strcmp(a, "-h") || !strcmp(a, "--help")) { print_usage(stdout); exit(0); }
        if (!strcmp(a, "-v")) { P->verbose = 1; continue; }

        if (need(i, argc, 1, a, err, errlen)) return -1;
        const char *v = argv[i + 1];

        if (!strcmp(a, "-model")) {
            if (!strcmp(v, "grn")) P->model = MODEL_GRN;
            else if (!strcmp(v, "direct")) P->model = MODEL_DIRECT;
            else BAD(a, v);
        } else if (!strcmp(a, "-cycle")) {
            if (!strcmp(v, "min")) P->cycle_fit = CYCLE_MIN;
            else if (!strcmp(v, "mean")) P->cycle_fit = CYCLE_MEAN;
            else BAD(a, v);
        } else if (!strcmp(a, "-recomb_mode")) {
            if (!strcmp(v, "free")) P->recomb_mode = RECOMB_FREE;
            else if (!strcmp(v, "crossover")) P->recomb_mode = RECOMB_CROSSOVER;
            else BAD(a, v);
        } else if (!strcmp(a, "-init")) {
            if (!strcmp(v, "random")) P->init = INIT_RANDOM;
            else if (!strcmp(v, "clonal")) P->init = INIT_CLONAL;
            else BAD(a, v);
        } else if (!strcmp(a, "-init_file")) {
            if (strlen(v) >= sizeof P->init_file) BAD(a, v);
            strcpy(P->init_file, v);
            P->init = INIT_FILE;
        } else if (!strcmp(a, "-out")) {
            if (strlen(v) >= sizeof P->out_prefix) BAD(a, v);
            strcpy(P->out_prefix, v);
        } else if (!strcmp(a, "-target") || !strcmp(a, "-init_state") || !strcmp(a, "-init_pheno")) {
            char *dst = !strcmp(a, "-target") ? P->target_str
                      : !strcmp(a, "-init_state") ? P->init_state_str : P->init_pheno_str;
            if (strlen(v) >= 64) BAD(a, v);
            strcpy(dst, v);
        } else if (!strcmp(a, "-init_range")) {
            long lo, hi;
            if (need(i, argc, 2, a, err, errlen)) return -1;
            if (to_long(argv[i + 1], &lo) || to_long(argv[i + 2], &hi) || lo < 0 || hi < lo || hi > 0x7FFFFFFFl)
                BAD(a, argv[i + 1]);
            P->init_min = (uint32_t)lo;
            P->init_max = (uint32_t)hi;
            i += 2;
            continue;
        } else if (!strcmp(a, "-shift")) {
            long t, k;
            if (need(i, argc, 2, a, err, errlen)) return -1;
            if (to_long(argv[i + 1], &t) || to_long(argv[i + 2], &k) || t < 1 || k < 1)
                BAD(a, argv[i + 1]);
            P->shift_every = t;
            P->shift_genes = (int)k;
            i += 2;
            continue;
        } else if (!strcmp(a, "-eN")) {
            long g, sz;
            if (need(i, argc, 2, a, err, errlen)) return -1;
            if (to_long(argv[i + 1], &g) || to_long(argv[i + 2], &sz) || g < 1 || sz < 1 || sz > 100000000l)
                BAD(a, argv[i + 1]);
            if (P->n_events >= MAX_EVENTS) { snprintf(err, errlen, "too many -eN events"); return -1; }
            P->events[P->n_events].generation = (int)g;
            P->events[P->n_events].size = (int)sz;
            P->n_events++;
            i += 2;
            continue;
        }
        /* integer options */
        else if (!strcmp(a, "-n"))           { if (to_long(v, &l)) BAD(a, v); P->n = (int)l; }
        else if (!strcmp(a, "-bits"))        { if (to_long(v, &l)) BAD(a, v); P->bits = (int)l; }
        else if (!strcmp(a, "-N"))           { if (to_long(v, &l)) BAD(a, v); P->N = (int)l; }
        else if (!strcmp(a, "-generations")) { if (to_long(v, &l)) BAD(a, v); P->generations = l; }
        else if (!strcmp(a, "-selection"))   { if (to_long(v, &l) || (l != 0 && l != 1)) BAD(a, v); P->selection = (int)l; }
        else if (!strcmp(a, "-switch"))      { if (to_long(v, &l) || l < 1) BAD(a, v); P->switch_gen = l; }
        else if (!strcmp(a, "-target_ones")) { if (to_long(v, &l) || l < 0) BAD(a, v); P->target_ones = (int)l; }
        else if (!strcmp(a, "-key_genes"))   { if (to_long(v, &l) || l < 0) BAD(a, v); P->key_genes = (int)l; }
        else if (!strcmp(a, "-extra_gens"))  { if (to_long(v, &l) || l < 0) BAD(a, v); P->extra_gens = l; }
        else if (!strcmp(a, "-freq"))        { if (to_long(v, &l) || l < 1) BAD(a, v); P->freq = l; }
        else if (!strcmp(a, "-dump_freq"))   { if (to_long(v, &l) || l < 0) BAD(a, v); P->dump_freq = l; }
        else if (!strcmp(a, "-rob"))         { if (to_long(v, &l) || l < 0) BAD(a, v); P->rob_mutations = (int)l; }
        else if (!strcmp(a, "-neigh"))       { if (to_long(v, &l) || l < 0) BAD(a, v); P->neigh_sample = (int)l; }
        else if (!strcmp(a, "-neigh2"))      { if (to_long(v, &l) || l < 0) BAD(a, v); P->neigh2 = l; }
        else if (!strcmp(a, "-null_walk"))   { if (to_long(v, &l) || l < 0) BAD(a, v); P->null_walk = l; }
        else if (!strcmp(a, "-lineage_out")) { if (to_long(v, &l) || l < 0 || l > 1000000) BAD(a, v); P->lineage_out = (int)l; }
        else if (!strcmp(a, "-trans"))       { if (to_long(v, &l) || l < 1) BAD(a, v); P->trans_from = l; }
        else if (!strcmp(a, "-lineage"))     { if (to_long(v, &l) || l < 0 || l > 100000) BAD(a, v); P->lineage = (int)l; }
        else if (!strcmp(a, "-shift_start")) { if (to_long(v, &l) || l < 1) BAD(a, v); P->shift_start = l; }
        else if (!strcmp(a, "-seed"))        { if (to_long(v, &l) || l < 0) BAD(a, v); P->seed = (unsigned long)l; }
        /* real options */
        else if (!strcmp(a, "-mu"))             { if (to_double(v, &d)) BAD(a, v); P->mu = d; }
        else if (!strcmp(a, "-p_ctrl"))         { if (to_double(v, &d)) BAD(a, v); P->p_ctrl = d; }
        else if (!strcmp(a, "-recomb"))         { if (to_double(v, &d)) BAD(a, v); P->recomb = d; }
        else if (!strcmp(a, "-s"))              { if (to_double(v, &d)) BAD(a, v); P->s = d; }
        else if (!strcmp(a, "-p"))              { if (to_double(v, &d)) BAD(a, v); P->p = d; }
        else if (!strcmp(a, "-target_fitness")) { if (to_double(v, &d)) BAD(a, v); P->target_fitness = d; }
        else {
            snprintf(err, errlen, "unknown option '%s' (try -h)", a);
            return -1;
        }
        ++i;
    }
    return 0;
}

/* "1101" -> bit i set when character i is '1' (gene 0 first). */
int parse_bitstring(const char *s, int n, uint32_t *out)
{
    if ((int)strlen(s) != n) return -1;
    uint32_t v = 0;
    for (int i = 0; i < n; ++i) {
        if (s[i] == '1') v |= 1u << i;
        else if (s[i] != '0') return -1;
    }
    *out = v;
    return 0;
}

static int cmp_event(const void *a, const void *b)
{
    const size_event *x = a, *y = b;
    return (x->generation > y->generation) - (x->generation < y->generation);
}

int params_validate(params *P, char *err, size_t errlen)
{
#define FAIL(...) do { snprintf(err, errlen, __VA_ARGS__); return -1; } while (0)
    if (P->n < 1 || P->n > MAX_GENES) FAIL("-n must be in 1..%d", MAX_GENES);
    if (P->bits < 2 || P->bits > MAX_BITS) FAIL("-bits must be in 2..%d", MAX_BITS);
    if (P->N < 1) FAIL("-N must be >= 1");
    if (P->generations < 0) FAIL("-generations must be >= 0");
    if (!(P->mu >= 0)) FAIL("-mu must be >= 0");
    if (!(P->p_ctrl >= 0 && P->p_ctrl <= 1)) FAIL("-p_ctrl must be in [0,1]");
    if (!(P->recomb >= 0 && P->recomb <= 1)) FAIL("-recomb must be in [0,1]");
    if (P->recomb > 0 && P->recomb_mode == RECOMB_CROSSOVER && P->n < 2)
        FAIL("-recomb_mode crossover needs n >= 2");
    if (!(P->s > 0)) FAIL("-s must be > 0");
    if (!(P->p > 0)) FAIL("-p must be > 0");

    if (P->key_genes < 0) P->key_genes = P->n;
    if (P->key_genes > P->n) FAIL("-key_genes must be <= n");

    uint32_t all = region_mask(P->n);
    if (P->target_str[0] && P->target_ones >= 0) FAIL("use only one of -target and -target_ones");
    if (P->target_str[0]) {
        if (parse_bitstring(P->target_str, P->n, &P->target))
            FAIL("-target must be a string of exactly n=%d characters 0/1", P->n);
    } else if (P->target_ones >= 0) {
        if (P->target_ones > P->n) FAIL("-target_ones must be <= n");
        P->target = region_mask(P->target_ones);
    } else {
        P->target = all;
    }
    if (P->init_state_str[0]) {
        if (parse_bitstring(P->init_state_str, P->n, &P->init_state))
            FAIL("-init_state must be a string of exactly n=%d characters 0/1", P->n);
    } else {
        P->init_state = all;
    }
    if (P->init_pheno_str[0]) {
        if (P->model != MODEL_DIRECT) FAIL("-init_pheno only applies to -model direct");
        if (parse_bitstring(P->init_pheno_str, P->n, &P->init_pheno))
            FAIL("-init_pheno must be a string of exactly n=%d characters 0/1", P->n);
    } else {
        P->init_pheno = 0;
    }

    if (P->null_walk > 0 && P->neigh_sample == 0) FAIL("-null_walk needs -neigh");
    if (P->neigh2 > 0 && P->neigh_sample == 0) FAIL("-neigh2 needs -neigh");
    if (P->lineage_out > 0 && P->lineage == 0) FAIL("-lineage_out needs -lineage");
    if (P->lineage_out > 0 || P->trans_from >= 0) {
        /* both describe transmission between fixed fitness classes */
        if (P->shift_every > 0) FAIL("-lineage_out and -trans need a constant environment (no -shift)");
        if (P->cycle_fit != CYCLE_MIN) FAIL("-lineage_out and -trans need -cycle min");
        if (!P->selection || P->switch_gen >= 0) FAIL("-lineage_out and -trans need selection throughout");
    }
    if (P->shift_every > 0) {
        if (P->shift_genes > P->key_genes) FAIL("-shift K must be <= key_genes = %d", P->key_genes);
        if (P->shift_start < 0) P->shift_start = P->shift_every;
    } else if (P->shift_start >= 0) {
        FAIL("-shift_start needs -shift");
    }

    uint32_t rmask = region_mask(P->bits);
    if (P->init_max == 0xFFFFFFFFu) P->init_max = rmask;
    if (P->init_max > rmask) FAIL("-init_range MAX must be <= 2^bits - 1 = %u", rmask);
    if (P->model == MODEL_DIRECT && P->init == INIT_FILE) FAIL("-init_file only applies to -model grn");

    qsort(P->events, P->n_events, sizeof(size_event), cmp_event);
    for (int e = 1; e < P->n_events; ++e)
        if (P->events[e].generation == P->events[e - 1].generation)
            FAIL("two -eN events at generation %d", P->events[e].generation);
    return 0;
#undef FAIL
}

void params_write(const params *P, FILE *f)
{
    char t[MAX_GENES + 1], s0[MAX_GENES + 1], ip[MAX_GENES + 1];
    for (int i = 0; i < P->n; ++i) {
        t[i]  = (P->target >> i) & 1u ? '1' : '0';
        s0[i] = (P->init_state >> i) & 1u ? '1' : '0';
        ip[i] = (P->init_pheno >> i) & 1u ? '1' : '0';
    }
    t[P->n] = s0[P->n] = ip[P->n] = '\0';
    const char *init = P->init == INIT_FILE ? "file" : P->init == INIT_CLONAL ? "clonal" : "random";

    fprintf(f, "version\t%s\n", EVONET_VERSION);
    fprintf(f, "seed\t%lu\n", P->seed);
    fprintf(f, "model\t%s\n", P->model == MODEL_GRN ? "grn" : "direct");
    fprintf(f, "n\t%d\nbits\t%d\ninit_state\t%s\ncycle\t%s\n", P->n, P->bits, s0,
            P->cycle_fit == CYCLE_MIN ? "min" : "mean");
    fprintf(f, "N\t%d\ngenerations\t%ld\nselection\t%d\nswitch\t%ld\n", P->N, P->generations,
            P->selection, P->switch_gen);
    for (int e = 0; e < P->n_events; ++e)
        fprintf(f, "event\t%d\t%d\n", P->events[e].generation, P->events[e].size);
    fprintf(f, "s\t%g\np\t%g\ntarget\t%s\nkey_genes\t%d\n", P->s, P->p, t, P->key_genes);
    fprintf(f, "mu\t%g\np_ctrl\t%g\nrecomb\t%g\nrecomb_mode\t%s\n", P->mu, P->p_ctrl, P->recomb,
            P->recomb_mode == RECOMB_FREE ? "free" : "crossover");
    fprintf(f, "init\t%s\ninit_range\t%u\t%u\n", init, P->init_min, P->init_max);
    if (P->init == INIT_FILE) fprintf(f, "init_file\t%s\n", P->init_file);
    if (P->model == MODEL_DIRECT) fprintf(f, "init_pheno\t%s\n", ip);
    fprintf(f, "target_fitness\t%g\nextra_gens\t%ld\nfreq\t%ld\ndump_freq\t%ld\nrob\t%d\nneigh\t%d\n",
            P->target_fitness, P->extra_gens, P->freq, P->dump_freq, P->rob_mutations, P->neigh_sample);
    fprintf(f, "neigh2\t%ld\nlineage_out\t%d\ntrans\t%ld\n", P->neigh2, P->lineage_out, P->trans_from);
    fprintf(f, "null_walk\t%ld\nlineage\t%d\nshift\t%ld\t%d\nshift_start\t%ld\n", P->null_walk,
            P->lineage, P->shift_every, P->shift_genes, P->shift_start);
}
