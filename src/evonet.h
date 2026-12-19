/*
 * evonet: forward simulation of gene regulatory network (GRN) evolution.
 *
 * Genotype (model "grn"): every gene i has two regulatory regions, each a
 * string of `bits` bits stored in a uint32_t:
 *   R1[i]  cis region of gene i (how gene i is regulated)
 *   R2[i]  trans product of gene i (how gene i regulates others)
 * Bit 0 of each region is a control bit:
 *   R1[i] bit 0 == 0  -> gene i ignores all regulators (no inputs)
 *   R2[j] bit 0 == 1  -> gene j is an activator, 0 -> a repressor
 * Bits 1..bits-1 are "binding" bits. The strength with which gene j
 * regulates gene i is the number of shared binding bits:
 *   W[i][j] = sign(j) * popcount((R1[i] >> 1) & (R2[j] >> 1))   if R1[i] bit0
 *           = 0                                                otherwise
 * The normalised strength W / (bits - 1) lies in [-1, 1].
 *
 * Development: binary states s_i in {0,1}, all genes start in `init_state`.
 *   s_i(t+1) = 1  if  sum_j W[i][j] s_j(t) > 0,  else 0
 * The map is iterated until a state repeats (fixed point or cycle). The
 * phenotype is the attractor.
 *
 * Model "direct": the genotype is the phenotype (n bits); a mutation flips
 * one phenotype bit. Everything else (selection, fitness, output) is shared
 * with the GRN model, so the two can be compared on identical terms.
 */
#ifndef EVONET_H
#define EVONET_H

#include <stdint.h>
#include <stdio.h>
#include <gsl/gsl_rng.h>

#define EVONET_VERSION "2.0.0-dev"
#define MAX_GENES 16          /* development state fits in uint32, 2^16 states */
#define MAX_BITS 31           /* region width, incl. control bit */
#define MAX_EVENTS 256

typedef enum { MODEL_GRN = 0, MODEL_DIRECT = 1 } model_t;
typedef enum { RECOMB_FREE = 0, RECOMB_CROSSOVER = 1 } recomb_t;
typedef enum { CYCLE_MIN = 0, CYCLE_MEAN = 1 } cycle_fit_t;
typedef enum { INIT_RANDOM = 0, INIT_CLONAL = 1, INIT_FILE = 2 } init_t;

typedef struct {
    int generation;
    int size;
} size_event;

typedef struct {
    /* model */
    model_t model;
    int n;                 /* genes */
    int bits;              /* bits per region incl. control bit */
    uint32_t init_state;   /* developmental starting state (bit i = gene i) */
    cycle_fit_t cycle_fit; /* fitness of a cyclic attractor */

    /* population */
    int N;
    long generations;      /* maximum number of generations */
    int selection;         /* 1 = fitness-proportional, 0 = neutral */
    long switch_gen;       /* toggle selection at this generation (-1 = never) */
    size_event events[MAX_EVENTS];
    int n_events;

    /* mutation */
    double mu;             /* Poisson mean number of mutations per offspring */
    double p_ctrl;         /* probability a mutation hits the control bit */

    /* recombination */
    double recomb;         /* probability an offspring has two parents */
    recomb_t recomb_mode;

    /* fitness: f(d) = exp(-(d^p) / s), d = mismatches over key genes */
    double s;
    double p;
    uint32_t target;       /* optimal phenotype (bit i = gene i) */
    int key_genes;         /* genes 0..key_genes-1 are under selection */

    /* initialisation */
    init_t init;
    uint32_t init_min, init_max;  /* random R1/R2 values in [min,max] */
    char init_file[1024];
    uint32_t init_pheno;   /* direct model starting phenotype */

    /* stopping */
    double target_fitness; /* stop when mean fitness >= this (<0 = never) */
    long extra_gens;       /* keep going this many generations after that */

    /* output */
    long freq;             /* stats every freq generations */
    long dump_freq;        /* population dump every dump_freq generations (0 = never) */
    int rob_mutations;     /* robustness test: mutations per probe (0 = off) */
    int neigh_sample;      /* individuals whose full 1-mutant neighbourhood is scored (0 = off) */
    long null_walk;        /* neutral-walk length for the neighbourhood null (0 = off) */
    long neigh2;           /* random double mutants scored per -neigh genotype (0 = off) */
    int lineage;           /* K: report contributions of generation g-K to g (0 = off) */
    int lineage_out;       /* M: per-ancestor table, M simulated offspring each (0 = off) */
    long trans_from;       /* count parent->offspring fitness-class transitions from this
                            * generation on (-1 = off) */

    /* changing environment: from shift_start on, every shift_every generations,
     * K distinct random key genes of the target are flipped */
    long shift_every;      /* 0 = constant environment */
    long shift_start;      /* first shift (default shift_every) */
    int shift_genes;
    char out_prefix[1024];
    int verbose;

    unsigned long seed;

    /* raw command-line strings, resolved by params_validate once n is known */
    char target_str[64];
    int target_ones;       /* -1 = unset */
    char init_state_str[64];
    char init_pheno_str[64];
} params;

typedef struct {
    uint32_t r1[MAX_GENES];
    uint32_t r2[MAX_GENES];
    uint32_t pheno;        /* representative attractor state (worst state of a cycle) */
    int period;            /* attractor length: 1 = fixed point */
    int dist;              /* mismatches of pheno against target over key genes */
    double fitness;
    int parent1, parent2;  /* indices in previous generation (-1 if none) */
    int n_mut;             /* mutations received at birth */
} indiv;

typedef struct {
    int N;
    indiv *ind;
} population;

/* ---- grn.c ---- */
int  interaction(uint32_t r1_i, uint32_t r2_j);
void interaction_matrix(const indiv *x, int n, int W[MAX_GENES][MAX_GENES]);
uint32_t develop_step(int W[MAX_GENES][MAX_GENES], int n, uint32_t s);
/* Finds the attractor reached from init. Returns the period; fills *first
 * with one state of the attractor (the first one reached). */
int  find_attractor(int W[MAX_GENES][MAX_GENES], int n, uint32_t init, uint32_t *first);
void fitness_table(const params *P, double *lut);   /* lut[0..key_genes] */
int  phenotype_distance(uint32_t pheno, const params *P);
void evaluate(indiv *x, const params *P, const double *lut);
/* Scores every single-bit mutant of x, weighting each by its probability under
 * the mutation model, and returns the probability that a random mutation is
 * beneficial / neutral / deleterious (fitness higher / equal / lower).
 * *mean_fit (if not NULL) receives the expected fitness of a random mutant:
 * the quality of the neighbourhood as a whole, whether or not it holds
 * genotypes fitter than x. */
void neighbourhood(const indiv *x, const params *P, const double *lut,
                   double *better, double *neutral, double *worse, double *mean_fit);
/* Random walk of `steps` proposals under the mutation model, accepting only
 * mutants with the same fitness as x. The proposal is symmetric, so the walk
 * samples the neutral set of x (its connected part) uniformly in the limit. */
void neutral_walk(indiv *x, const params *P, const double *lut, long steps, gsl_rng *r);
/* Two-step neighbourhood by Monte Carlo: `samples` double mutants, each two
 * successive single mutations under the mutation model. *better: fraction
 * fitter than x; *staged: fraction whose first mutation is neutral and whose
 * double mutant is fitter (a route reachable by drift, then selection). */
void neighbourhood2(const indiv *x, const params *P, const double *lut, long samples,
                    gsl_rng *r, double *better, double *staged);
/* Flips k distinct genes of the target among genes 0..key_genes-1. */
void shift_target(params *P, int k, gsl_rng *r);
/* Mean |W| between neighbouring genes divided by mean |W| over all i != j
 * (NaN if the network has no interactions or n < 3). */
double adjacency_ratio(const indiv *x, int n);

/* ---- population.c ---- */
uint32_t region_mask(int bits);
void mutate(indiv *x, const params *P, gsl_rng *r, int n_mutations);
/* Index of the individual at position u of the cumulative weights cum[0..n-1]. */
int  pick_weighted(const double *cum, int n, double u);
void recombine(indiv *child, const indiv *a, const indiv *b, const params *P, gsl_rng *r);
int  init_population(population *pop, const params *P, gsl_rng *r, char *err, size_t errlen);
void reproduce(const population *parents, population *children, const params *P,
               int selection, gsl_rng *r, const double *lut, double *cum);
int  count_genotypes(const population *pop, const params *P);

/* ---- sim.c ---- */
typedef struct {
    long gen;
    int N;
    double mean_fit, sd_fit, max_fit;
    double frac_opt;       /* fraction with distance 0 */
    double mean_dist;
    int n_genotypes;
    double frac_cyclic;
    double mean_open_nonkey;
    double rob_same_pheno; /* fraction of mutants with unchanged attractor (NaN if off) */
    double rob_mean_fit_ratio;
    double rob_same_topology; /* fraction of mutants whose interaction-sign matrix is unchanged (NaN if off) */
    double neigh_better, neigh_neutral, neigh_worse;  /* NaN if off */
    double neigh_mean_fit; /* expected fitness of a random single mutant */
    double frac_recomb;    /* fraction of offspring with two parents */
    double po_slope;       /* regression of offspring on (mid)parent fitness, all offspring */
    double po_slope_recomb;/* the same, recombinant offspring only (NaN if none) */
    double recomb_fit_ratio; /* mean offspring / mid-parent fitness, recombinants */
    double po_slope_clonal;  /* the same slope, clonal offspring only */
    double sel_diff;         /* selection differential on fitness of the parent generation: V/mean */
    double trans_loss;       /* mean parent-generation fitness minus predicted offspring
                              * fitness of a parent of that fitness (a + b*mean) */
    double null_better, null_neutral, null_worse;     /* neighbourhood after a neutral walk (NaN if off) */
    double null_mean_fit;
    double lin_cor;        /* corr(fitness at g-K, pedigree contribution to g) (NaN if off) */
    double lin_slope;      /* slope of relative contribution on relative fitness */
    double lin_frac;       /* fraction of generation g-K with descendants at g */
    double adj_ratio;      /* mean |W| between neighbouring genes / mean |W| over all pairs i != j */
    double neigh2_better;  /* P(random double mutant fitter than x) (NaN if off) */
    double neigh2_staged;  /* P(first mutation neutral and the double mutant fitter) */
    double null2_better, null2_staged; /* the same after the neutral walk */
    uint32_t target;       /* current optimum */
} gen_stats;

/* Pedigree record of the last K+1 generations, for -lineage. */
typedef struct {
    int K, cap;
    long filled;           /* generations recorded so far */
    int *N;                /* [K+1] */
    int *p1, *p2;          /* [(K+1) * cap] parent indices into the previous generation */
    double *fit;           /* [(K+1) * cap] */
    double *c, *c2;        /* work arrays [cap] */
    indiv *ind;            /* [(K+1) * cap] genotypes, NULL unless kept */
} pedigree;

/* Parent -> offspring fitness-class counts (class = mismatches to the target). */
typedef struct {
    long long clonal[MAX_GENES + 1][MAX_GENES + 1];
    long long recomb[MAX_GENES + 1][MAX_GENES + 1];  /* each recombinant counts once per parent */
    long long occupancy[MAX_GENES + 1];              /* individuals per class, parent generations */
    long generations;
} trans_counts;

/* Output streams of a run; any may be NULL. */
typedef struct {
    FILE *stats, *pop, *trans, *lineage;
} outputs;


/* parents: the generation the individuals of pop were drawn from (NULL at
 * generation 0); the parent-offspring columns are NaN without it. */
void compute_stats(const population *pop, const population *parents, const params *P, long gen,
                   gsl_rng *rob_rng, gsl_rng *neigh_rng, const double *lut, gen_stats *st);
int  pedigree_init(pedigree *pd, int K, int cap, int keep_genotypes);
void pedigree_free(pedigree *pd);
void pedigree_record(pedigree *pd, const population *pop);
/* Contributions of the generation recorded K generations ago to the latest
 * one: every individual of the latest generation counts 1, and each
 * contribution is passed to the parent (clonal) or split 1/2-1/2 between the
 * two parents (recombinant). Fills lin_* (NaN until K+1 generations exist). */
void pedigree_stats(pedigree *pd, gen_stats *st);
/* Contributions of the generation recorded `back` generations before the
 * latest to the one `lag` generations after it (lag <= back <= K). Returns
 * them (valid until the next pedigree call), or NULL if not yet recorded. */
const double *pedigree_contributions(pedigree *pd, int back, int lag);
void count_transitions(trans_counts *tc, const population *children, const population *parents);
/* Simulates M offspring of individual i of `parents` exactly as reproduce()
 * would (mate chosen by fitness, recombination, mutation); hist[d] receives
 * the fraction in class d. Returns the mean offspring fitness. */
double offspring_distribution(const indiv *parents, const double *cum, int N, int i, int M,
                              const params *P, const double *lut, gsl_rng *r, double *hist);
/* Runs the simulation. Returns the last generation
 * simulated, or -1 on error. */
long run_simulation(const params *P, const outputs *out, char *err, size_t errlen);

/* ---- params.c ---- */
void params_default(params *P);
int  params_parse(params *P, int argc, char **argv, char *err, size_t errlen);
int  params_validate(params *P, char *err, size_t errlen);
void params_write(const params *P, FILE *f);
int  parse_bitstring(const char *s, int n, uint32_t *out);
void print_usage(FILE *f);

#endif
