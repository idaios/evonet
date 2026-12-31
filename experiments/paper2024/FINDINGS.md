# Reruns of Papadadonakis et al. 2024 (PeerJ 12:e17918): findings

Produced by `run_paper2024.py` (5,740 runs, 0 failed) and `analyze_paper2024.py`
(tables in `results/paper2024/analysis_<fig>.txt`, not tracked). Revised after an independent review (Dec 2026).

**Arms:**

- **archived code**: the Zenodo code (`legacy/`), unchanged except that the output calls commented out in
  `evo_net_list.c:262-270` are switched back on by an environment variable. It is run single-threaded.
- **version 2 (v2)**: the rewritten simulator, run with `-p 0.5` (the archived fitness exp(-sqrt(d)/5)).
- **v2, control-bit rate 0.043**: the archived code's effective rate of control-bit flips. That is 1/30 ordinary flips of
  bit 0, plus the 1% one-way flips. v2's default is 0.01. This is the ablation for the speed difference between the codes.

**Starts:**

- **paper start**: the paper's description. cis is closed and trans is activating, with R1 = 10 and R2 = 11 for every gene.
- **script start**: the start file used by the archived scripts (`write_file.R`): 50 rows with open cis and repressors,
  then 50 NA rows. At N = 500 the archived code fills the remaining individuals from memory that was never initialised.

**Settings.** These follow the archived scripts where they exist (N 500, mu >= 0.05). The paper's "N = 100, mu = 0.005 unless
stated" reaches only fitness 0.67 in 15,000 generations (Fig 2 rerun). The paper's figures that run to the optimum cannot have
used it.

| Figure | Published claim | Rerun | Verdict |
|---|---|---|---|
| Fig 2 | fitness rises in steps, 0.531 -> 0.707 in 15,000 gens (N 100, mu 0.005) | paper start: archived code gains >= 3 fitness levels in 18/20 runs (final 0.670); v2 in 5/20 (final 0.568); v2 with the archived control-bit rate in 20/20 (final 0.730). Script start: no run leaves 0.531 | rise reproduced with the paper start only; the ladder shape itself was not quantified |
| Distinct networks | 17,110 (selection) vs 5,105 (neutral) | archived 461 vs 72 (ratio 6.4, p = 1e-7); v2 132 vs 16 (ratio 8.5, p = 8e-6) | direction reproduced. The published counts exceed the maximum possible under the stated settings: N 100 x mu 0.005 x 15,000 gens gives about 7,500 mutation events per run. So the magnitudes are not comparable. From the paper start (cis closed, W = 0) most mutations do not change W, which keeps counts low by construction |
| Fig 3 | 14 networks above N/2 on one plateau (d = 8) | on the d = 8 plateau: archived 3 [2, 5] (20 runs), v2 6 [3, 9] (13 runs) | fewer per plateau than published |
| Fig S1 | time between steps falls with mu, mostly at the first step | time to 0.95: archived 1,205 -> 460, v2 2,466 -> 829 (Spearman -0.87 both) | time falls with mu at every step. The first step is the longest in the archived code, and in v2 for mu >= 0.1. "Mostly at the first step" is not supported: the drop is similar at every step |
| Fig S2 | intermediate recombination fastest, 0.15 fastest | archived R1R2: any recombination faster than none (1,200 vs 685-805 gens), no optimum; among rates > 0, slightly faster at higher rates (Spearman -0.17, p = 0.035). v2: 0.15 fastest (0.15 vs other rates > 0 pooled, p = 0.017), but the omnibus test over rates > 0 gives p = 0.19 | archived: no optimum; v2: weakly consistent with 0.15 fastest, not significant overall |
| Fig S2, row swapping (probable model, from the script names) | as above | time rises monotonically with rate, 1,220 -> 4,595 | the archived row swapping is broken (first parent from the last group, whole vectors copied) and slows adaptation |
| Fig S4 | R1R2 faster than (Results) / similar to (Discussion) row swapping | faster, because row swapping is broken | not a test of Wagner's model |
| Fig S3 | 1111111111, 1111100000 faster with recombination; 1100110011, 1010101010 slower | archived: faster with recombination for all four (p = 2e-6, 0.005, 0.002, 0.16). v2: same direction (p = 0.015, 0.26, 0.022, 0.52). Bonferroni over 8 tests (p < 0.006): three archived results survive, no v2 result | recombination never detectably slowed adaptation. 1100110011 contradicts the paper (faster in both codes, significant in the archived code). 1010101010 is inconclusive |
| Fig 4 | expression robustness ~1 -> 0.45 -> 0.65; topology 0.53 -> 0.03 -> 0.14 (fall, then partial recovery) | **script start, archived code:** expression 0.996 -> 0.39 -> 0.60, topology 0.50 -> 0.015 -> 0.026 [0.007, 0.17]. Paper start: archived expression flat 0.77-0.81, topology 0.75 -> 0.40; v2 expression flat 0.93, topology 0.91 -> 0.31, recovering after the optimum from 0.23 to 0.40 (24/30 runs up, p = 0.001) | **reproduced with the script start**, not with the paper's described start. The fall and recovery are mostly the departure from that start: silent all-repressor networks are trivially robust. At the paper start the values at d = 10 reflect the control-bit rate ((1-1/60)^15 = 0.78 archived, (1-0.005)^15 = 0.93 v2). No null was run |
| Fig 5 | open neutral genes rise to ~4.3 of 5, fall to ~3.9 at the optimum | paper start: ~0.02 at every fitness level (both codes). Script start (archived): rises 0 -> 1.4 by fitness 0.82. v2 after the optimum: bimodal; runs with >= 1 open gene go from 3/30 to 9/30 between the first and last 500 of 3,000 generations | not reproduced. A rise appears only with the script start, and is smaller (1.4 at fitness 0.82; the figure reaches 4.3 at 0.98, a level the archived code never samples). No fall: in v2 open genes increase after the optimum. The archived code stops at 0.95 (no bonus generations), so the published points above 0.95 came from another build |
| Fig 6 | GRN reaches 0.95 faster than no GRN at high mu (robustness) | archived GRN (script start) 4,940 -> 2,675; fitnessSimple 49 -> cap (82/100 capped at mu 0.10). v2 with one fitness function: no GRN 128 -> cap (98/100); GRN 2,493 -> 1,518 (paper start) | numbers reproduced; the interpretation is not supported (below) |

## Fig 6 in detail

- The published figure compares two fitness functions: exp(-sqrt(d)/5) for the GRN and exp(-d^2/5) without it. With the same
  function, the GRN is still slower at mu = 0.05 (2,493 vs 128 generations for sqrt; 399 vs 48 for d^2).
- **The load.** Without a GRN every mutation at the optimum is deleterious. In capped runs, mean fitness settles at about
  exp(-mu) + 0.003 (back mutation): 0.917 at mu 0.09 and 0.909 at mu 0.10. Its SD between generations is about 0.010 at N 500.
  Mean fitness 0.95 is therefore reached only by a fluctuation. That gives 130 and 180 generations at mu 0.06 and 0.07, and the
  explosion from 0.08.
- **The threshold depends on N.** At N 2,000 the fluctuations are halved (SD 0.004-0.005), and the explosion starts one step
  earlier: 3/20 capped at mu 0.07 and 20/20 from 0.08, against 0/100 and 0/100 at N 500.
- **Load-free endpoint.** Use the first generation in which more than half the population is optimal. The population without
  a GRN reaches it first at every mu (84-112 generations at N 500, about 90 at N 2,000, against 1,470-2,540 with the GRN).
- **The GRN's lower load, measured directly.** Over 3,000 generations past 0.95, mean fitness with the GRN is 0.9994-0.9996 at
  every mu from 0.05 to 0.10, against exp(-mu) = 0.951-0.905 without it.
- **Genome size versus network (review, Dec 2026).** mu is per genome: the GRN genome has 600 sites, the direct one 10. Arm
  `Vdirect_site` runs the direct model at mu/60, the same rate per site (equivalent to 590 neutral filler sites; 100 runs,
  3,000 generations past 0.95). Its load is 0.00092-0.00174 (mean fitness 0.99908-0.99826), close to mu/60; the GRN's is
  0.00035-0.00062, 2.3-3.2 times lower. Arm `Vgrn_neigh` (the `Vgrn_load` runs, same seeds and end generations, with
  `-neigh 50 -null_walk 20000`) gives the share of harmful mutations: 0.52-0.63% for the evolved GRN, against 1.14-1.22% for
  the neutral-walk null (a random genotype on the same optimum plateau; 20,000 and 60,000 steps agree) and 1/60 = 1.67% for
  the matched direct genome. So about 1.4-fold of the advantage is network structure and about 2-fold is selection for
  robust genotypes. At mu/60 the direct model still reaches 0.95 first (730-1,080 against 1,518-2,493 generations).
- So the figure shows that the GRN map, and selection on it, lower the load. It does not show faster adaptation.
- The archived GRN arm used the script start (as in `my_refresh.R`); the v2 arms used the paper start.

## Why the two codes differ in speed

v2 at the archived effective control-bit rate (0.043) climbs faster than the archived code. Time to 0.95 in S1 is 898 -> 394
generations, against 1,205 -> 460 archived and 2,466 -> 829 v2 at its default 0.01. Fig 6 GRN: 907 -> 599. Fig 2 final fitness:
0.730, against 0.670 archived. So the control-bit rate accounts for v2 being slower, and more. The rest probably comes from the
archived code's other mutation bugs, notably the out-of-range gene index that wastes about 1 in 11 mutations. This has not been
separated.

## Caveats

- The paper does not state the seeds, the sampling interval for network counts, the start file, or the parameters of Figs 4
  and 5. The figures were made with a build whose output calls differ from the archived code. The start file matters: Fig 2
  reproduces only with the paper start, Fig 4 only with the script start.
- 20-30 replicates per condition (100 for Fig 6), against the paper's 100. With n = 30, differences of about 20% in mean time
  are detectable. A non-significant result means no evidence of an effect, not evidence of none.
- Medians [IQR]; Mann-Whitney, Kruskal-Wallis, Spearman and Wilcoxon p values, uncorrected except where stated.
- The archived R1R2 recombination copies one parent when the crossover point is 0, so its effective rate is 0.9 x the stated
  rate. The archived stopping rule tests the previous generation's mean fitness (times up to 10 generations late).
- No nulls were run for Figs 4 and 5 (for example, robustness of random networks of equal fitness, or a model without neutral
  genes).
