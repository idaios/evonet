# evonet: evolution of gene regulatory networks

evonet is a forward-in-time, Wright–Fisher simulator of gene regulatory network (GRN)
evolution. Each gene's regulatory regions are bit strings, and interaction strengths come
from how much those strings overlap ("binding"). Selection acts on the network's
developmental attractor. The same program can also run a **direct** genotype = phenotype
model, so the two can be compared under identical mutation, selection and output.

Authors: Antonios Kioukis, Pavlos Pavlidis. Version 2 is a rewrite of the 2016–2019 code,
which is kept unchanged in [`legacy/`](legacy/) for reference. See
[Changes from the legacy code](#changes-from-the-legacy-code) before comparing results
from the two.

## Model

**Genotype.** Every gene `i` (n ≤ 16) has two regions of `bits` bits (default 30):

| region | role | bit 0 (control bit) | bits 1…bits-1 |
|---|---|---|---|
| `R1[i]` | cis: how gene *i* is regulated | 0 = gene *i* has no inputs | binding sites |
| `R2[i]` | trans: how gene *i* regulates others | 1 = activator, 0 = repressor | binding motif |

The effect of gene *j* on gene *i* is

    W[i][j] = ±popcount((R1[i] >> 1) & (R2[j] >> 1))    if R1[i] has its control bit set, else 0

with the sign given by `R2[j]`'s control bit. `W / (bits-1)` lies in [-1, 1].

**Development.** Gene states are 0/1 and all genes start on (`-init_state`).
`s_i(t+1) = 1` if `Σ_j W[i][j] s_j(t) > 0`, otherwise 0. The map is iterated until a state
repeats; Brent's algorithm finds the exact attractor, which is either a fixed point or a
cycle. Development uses exact integer arithmetic.

**Fitness.** `d` = number of key genes (`-key_genes`, genes 0…K-1) whose attractor state
differs from the target. Fitness is `f(d) = exp(-d^p / s)`; the default `p = 2` is
Gaussian. For a cycle, fitness is that of the worst state (`-cycle min`, default) or the
mean over the cycle (`-cycle mean`).

**Life cycle per generation.**
1. Draw N offspring parents, with probability proportional to fitness (`-selection 1`) or
   uniformly (`-selection 0`).
2. With probability `-recomb`, an offspring has two parents and inherits each gene, with
   its R1 and R2 together, from either parent (`free`) or across one crossover point
   (`crossover`).
3. Apply `Poisson(mu)` mutations. Each mutation flips one bit of a random region: the
   control bit with probability `-p_ctrl`, otherwise a random binding bit. Flips go in
   both directions.
4. Develop and evaluate.

**Direct model** (`-model direct`): the genotype is an n-bit phenotype and a mutation flips
one gene. Recombination, selection, fitness and output are identical to the GRN model.

## Build

Requires a C11 compiler and [GSL](https://www.gnu.org/software/gsl/).

```sh
make                                  # GSL installed system-wide
make GSL_PREFIX=$CONDA_PREFIX         # GSL from a conda environment
make test                             # unit tests + command-line tests
make sanitize                         # tests under AddressSanitizer/UBSan
```

## Usage

```sh
# GRN, 10 genes, all under selection toward "all genes on"; stop at mean fitness 0.95
./evonet -N 1000 -n 10 -mu 0.05 -s 5 -target_fitness 0.95 -generations 100000 -seed 1 -out grn

# the same with the direct genotype-phenotype map
./evonet -model direct -N 1000 -n 10 -mu 0.05 -s 5 -target_fitness 0.95 -generations 100000 -seed 1 -out direct

# 5 of 10 genes under selection; recombination; robustness probe; full dumps every 500 gens
./evonet -n 10 -key_genes 5 -target 1111100000 -recomb 0.5 -rob 1 -dump_freq 500 -out run

# start from given genotypes (one individual per line: R1[0..n-1] R2[0..n-1])
./evonet -n 10 -N 500 -init_file start.txt -out run

# changing environment (2 target genes flip every 200 generations); neighbourhoods of 40
# individuals against a neutral-walk null; pedigree contributions over 20 generations
./evonet -n 10 -bits 10 -N 500 -mu 0.5 -target 1100110011 -p 1 -shift 200 2 \
         -neigh 40 -null_walk 2000 -lineage 20 -recomb 0.5 -recomb_mode crossover -out run
```

Run `./evonet -h` for all options. Bit strings (`-target`, `-init_state`,
`-init_pheno`) list gene 0 first. Invalid or unknown options are errors.

## Output

| file | content |
|---|---|
| `PREFIX.info.txt` | command line, every parameter as used (including the seed), final generation, run time |
| `PREFIX.stats.tsv` | one line every `-freq` generations and at the last generation (columns below) |
| `PREFIX.pop.tsv` | with `-dump_freq K`: every individual every K generations: parents, number of mutations, R1/R2, phenotype, period, distance, fitness |

`stats.tsv` columns: `generation, N, selection, mean_fitness, sd_fitness, max_fitness,
frac_optimal, mean_distance, n_genotypes, frac_cyclic, mean_open_nonkey,
rob_same_phenotype, rob_fitness_ratio, neigh_better, neigh_neutral, neigh_worse,
frac_recombinant, po_slope, po_slope_recombinant, recomb_fitness_ratio,
neigh_mean_fitness, null_better, null_neutral, null_worse, null_mean_fitness, lineage_cor,
lineage_slope, lineage_frac, adj_ratio, po_slope_clonal, sel_diff, trans_loss, neigh2_better, neigh2_staged, null2_better,
null2_staged, rob_same_topology, target`. Columns that don't apply are `NA`.

- `mean_open_nonkey` counts genes outside the key set that are on.
- The robustness columns (`-rob K`) give the fraction of K-mutants whose attractor is
  unchanged, the mean mutant/parent fitness ratio, and (`rob_same_topology`) the fraction
  whose interaction-sign matrix is unchanged (the topology robustness of EvoNET 2024, Fig. 4).
- The three `neigh_*` columns (`-neigh K`) describe the single-mutant neighbourhood of K
  random individuals (everyone if K ≥ N). Every possible single-bit mutant is developed and
  weighted by its probability under the mutation model. The columns give the probability
  that a random mutation is beneficial, neutral or deleterious. `neigh_mean_fitness` is the
  expected fitness of a random single mutant: the quality of the neighbourhood as a whole,
  whether or not it holds genotypes fitter than the individual.
- The `null_*` columns (`-null_walk L`, needs `-neigh`) are the same four quantities for a
  null: each sampled genotype is moved by a random walk of L proposed mutations that accepts
  only mutants of equal fitness, and the neighbourhood of the end point is scored. The
  proposal is symmetric, so for large L the null samples genotypes of the same fitness
  (in the same connected neutral set) uniformly. Population minus null tells whether
  evolution has placed the population in better-than-random neighbourhoods.
- `neigh2_*` / `null2_*` (`-neigh2 M`, needs `-neigh`): M random double mutants (two
  successive random mutations) of each sampled genotype, and of its null-walk end point.
  `neigh2_better` is the fraction fitter than the genotype; `neigh2_staged` the fraction
  whose first mutation is neutral and whose double mutant is fitter, i.e. routes upward
  that drift can open. Monte Carlo, so the standard error is about sqrt(p/M) per genotype.
- The parent–offspring columns measure how well fitness is transmitted:
  - `frac_recombinant`: the fraction of offspring with two parents;
  - `po_slope`: the least-squares slope of offspring fitness on parent fitness (mid-parent
    for recombinants), over all offspring;
  - `po_slope_recombinant`: the same slope for recombinant offspring only;
  - `recomb_fitness_ratio`: mean offspring/mid-parent fitness among recombinants.

  - `po_slope_clonal`: the slope for clonal offspring only;
  - `sel_diff`: the selection differential on fitness, V/m (variance over mean fitness of
    the parent generation);
  - `trans_loss`: m - (a + b m), the expected fitness lost in transmission by a parent of
    mean fitness (a, b: intercept and slope over all offspring). Mean fitness changes by
    about `po_slope` x `sel_diff` - `trans_loss` per generation (see `theory/theory.md`).

  The slopes are `NA` when parents show no fitness variance.
- The `lineage_*` columns (`-lineage K`) follow the pedigree back K generations. Every
  individual alive at generation g counts 1; its count goes to its parent, or half to each
  of two parents. This gives each individual of generation g-K its contribution to
  generation g. `lineage_cor` is the correlation between that contribution and the
  individual's fitness, `lineage_slope` the slope of relative contribution on relative
  fitness, `lineage_frac` the fraction of generation g-K with any descendants at g.
- `-lineage_out M` (needs `-lineage K`) writes `PREFIX.lineage.tsv` at each stats line: one
  line per individual of the generation K back ("cohort"), with its parents, fitness class
  (`distance`), exact single-mutant neighbourhood, the fitness-class distribution of M
  simulated offspring (`off_d0`, `off_d1`, ...; same mating, recombination and mutation as
  the simulation, separate random stream), and its pedigree contributions 1, 2, 5, 10, ...,
  K generations later (`c1`, `c2`, ...).
- `-trans G` writes `PREFIX.trans.tsv`: counts of parent class to offspring class over all
  generations from G on. A recombinant counts once for each parent. `occupancy` rows give
  the number of individuals per class in the parent generations. Both options need a
  constant environment, selection, and `-cycle min`. Neither changes the evolutionary run.
- `adj_ratio`: mean |interaction| between genes next to each other on the chromosome divided
  by the mean over all pairs (1 = no clustering). Crossover recombination separates distant
  genes more often, so interactions may concentrate between neighbours.
- `target` is the current optimum (it changes with `-shift T K`: from `-shift_start`, every
  T generations K random key genes flip, before that generation's parents are chosen).
- The robustness, neighbourhood and null probes use their own random streams, so switching
  them on does not change the evolutionary trajectory. Environmental shifts also have their
  own stream, so the sequence of targets depends only on the seed.

Runs are exactly reproducible from the seed in `info.txt`.

## Changes from the legacy code

The legacy code contained bugs that change the biology. Results from it should not be
compared with version 2 without care.

- **Fitness function.** The legacy evonet used `exp(-sqrt(d)/s)` (`-p 0.5` here) while
  `fitnessSimple.c` used `exp(-d²/s)`. Comparing the two confounded the genotype-phenotype
  map with the fitness landscape. Here both models share one function.
- **Mutation.**
  - The control bit used to be hit by ordinary mutations (about 1/30 of them), and the
    dedicated control-bit path could only switch 1 → 0.
  - The mutated gene's index could fall outside the array.
  - Now the control bit is hit with probability `p_ctrl` exactly, in both directions.
- **Initial population.**
  - Only the first 10 individuals received random genotypes; the rest were read from
    uninitialised memory, which was usually zeros, i.e. empty networks.
  - A genotype file shorter than N was silently padded with zeros or memory junk.
  - Now every individual is initialised, and a short file is an error.
- **Cyclic attractors.** Fitness was taken from a single state, and the minimum leaked
  between individuals. Now the whole cycle is evaluated.
- **Recombination.**
  - "Row swapping" copied one parent's whole region vector.
  - With selection, the first parent was looked up from index 5000.
  - `-ploidy 2` did nothing unless `-recomb_rate` was also set.
  - Now there are two explicit gene-level modes.
- **Population-size events, target vector and run behaviour.**
  - Events could crash or double-count fitness.
  - Target vectors were read right to left.
  - OpenMP threads shared one random-number generator, so runs were not reproducible.
  - Memory leaked about 80 KB per generation, and most output files were never written.
- **Interaction strengths** were divided by 10 instead of `bits-1`, so they lay in
  ±2.9, not ±1. This does not affect development, which depends only on the sign of sums.
- **Dropped:** the neutral-region machinery, which was disabled in the legacy code;
  `gene_counts`, which were unused; and the O(N²) genotype hash, replaced by an exact
  O(N log N) count.
