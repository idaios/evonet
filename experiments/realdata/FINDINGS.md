# Real-data tests (December 2026)

Scripts: `fetch_data.sh` (downloads into `results/realdata/`), `analyze_gfp.py`,
`analyze_lagator.py`, `analyze_kemble.py`, `analyze_costanzo.py`, `analyze_vaishnav.py`,
`sim_neighbour_test.py` (the model counterpart of the GFP tests).
Outputs: `results/realdata/gfp/analysis_gfp.txt`, `results/realdata/analysis_lagator.txt`,
`results/realdata/analysis_kemble.txt`, `results/realdata/analysis_costanzo.txt`, `results/realdata/analysis_vaishnav.txt`,
`results/realdata/sim/analysis_sim.txt`.

## Data

* **GFP orthologues** (Gonzalez Somermeyer et al. 2022, eLife 11:e75842,
  doi:10.7554/eLife.75842): random-mutant libraries of amacGFP, cgreGFP and ppluGFP2, and
  avGFP from Sarkisyan et al. 2016, as the authors' final amino-acid tables; about 1,100–1,200
  single and 10,000–16,000 double mutants per background. Fluorescence is log10; effects are
  relative to each wild type. Per-barcode wild-type measurements are used for a noise control.
* **λ PR promoter** (Lagator et al. 2017, eLife 6:e25192, doi:10.7554/eLife.25192): 141 random
  double mutants of the PR cis-regulatory element with both single mutants, six biological
  replicates, with and without the CI repressor (Figure 3, source data 1).
* **Two promoters, two genes** (Kemble et al. 2020, Sci Adv 6:eabb2236, doi:10.1126/sciadv.abb2236,
  Data S1, from the Europe PMC supplementary archive): every point mutation in the −35 and −10
  hexamers of PLtetO-1 (driving araA) and PLlacO-1 (driving araB) of the E. coli L-arabinose pathway,
  36 per promoter, all 72 single-promoter mutants and all 1,296 combinations (one mutation in each
  promoter). Fitness is log relative fitness to the wild type per generation (Frel), the median over
  tens to thousands of barcodes, with bootstrap 95% CIs. Environments Env1–3 differ in inducer
  levels; Env1* is the authors' preliminary run at the Env1 levels (a replicate); EnvNoAra lacks
  arabinose (control). 133 cells hold the formula `=-Inf` (Excel shows `#NAME?`): barcodes lost during
  the competition, i.e. fitness below detection. They are censored low values (23 medians in Env1, 3 in
  Env1*, 2 in Env3, none in Env2), not missing ones. Data S2 gives each mutation's fitted change in enzyme
  activity, used to split pairs by direction (33 araA and 32 araB mutations lower expression; C11A, G7C,
  G7T, and for araB also A6T, raise it).

Thresholds: neutral = log10 effect ≥ −0.1; harmful = < −0.3 (two-fold, the authors' cut-off);
non-functional = below the dip between the dark and bright modes of each library's
fluorescence distribution.

## GFP

### T1. Equally functional backgrounds differ in how many mutations harm them (Theorem 4)

| background | fraction of single mutants not harmful (ν, ≥ −0.3) | non-functional | mean loss s of harmful but functional mutants |
|---|---|---|---|
| avGFP   | 0.798 [0.774, 0.822] | 0.086 | 0.66 |
| amacGFP | 0.828 [0.807, 0.849] | 0.098 | 0.69 |
| cgreGFP | 0.742 [0.716, 0.766] | 0.190 | 0.67 |
| ppluGFP2 | 0.898 [0.880, 0.916] | 0.043 | 0.74 |

* The backgrounds differ in ν by up to 0.156 (cgreGFP against ppluGFP2, Fisher p = 3·10⁻²³).
  Five of six pairs differ at p < 0.002 (avGFP–amacGFP p = 0.07).
* Mildness differs too, and the direction depends on what is counted. Among harmful mutants that
  keep some fluorescence, ppluGFP2's are the most severe (mean s 0.74 vs 0.66–0.69; Mann–Whitney
  p = 2·10⁻⁴, 2·10⁻³ and 0.02 against avGFP, cgreGFP and amacGFP). Over all harmful mutants, the
  mean of (1−s)/s is 0.31 (avGFP), 0.24 (amacGFP), 0.17 (cgreGFP) and 0.25 (ppluGFP2): cgreGFP's
  are the most severe.
* Theorem 4 says a difference in ν is worth U·Δν in a competition under mutation, a difference in
  mildness U²Δc/L, with c built from (1−s)/s. (The theorem's +½ per harmful mutation adds
  −½Δν·U²/L; it belongs with the count term and is left out of the mildness term here.) With the
  measured values the mildness term is 8·10⁻⁶ to 3·10⁻⁴ of the count term at U = 1
  (L ≈ 2,100 single-nucleotide mutations). This small ratio comes mostly from the 1/L factor, which
  bounds it by about U/L for any data, so it says little about GFP in particular. What the data add
  is that Δν between equally functional backgrounds is large (up to 0.16), so the first-order term
  is not negligible. This is the theorem applied to measured numbers, not a test of it: the data have
  no competitions; the theorem's μ is the spectral neutrality of a neutral set, of which the wild
  type's ν is only a proxy; ν here is an unweighted fraction over observed amino-acid substitutions
  while L counts nucleotide mutations; and the theorem is first order in U (see T4).
* Caveats: fluorescence is not fitness. The wild types are equally *functional* (all bright) but
  not equally bright (log10 3.72–4.50). avGFP was measured in a different study with a different
  mutagenesis protocol.

### T2. The wild type against its neutral one-step neighbours

For every double mutant m+x in which m is a neutral single mutant, compare whether x is harmful in
the wild type (single x) and in the neighbour m (double m+x against m's own fluorescence). Each
double enters once. Doubles are measured as one genotype and are noisier than singles, so a noise
null is subtracted: the effect of x plus wild-type-barcode residuals matched on cell count (50
draws per double). The 95% CI is a two-way bootstrap over m and x.

m's fluorescence is estimated *leave-one-out*: the median, over its other doubles with
wild-type-neutral partners, of logF(m+x′) − logF(x′). Using m's own single-mutant measurement
instead, which is also what selects m as neutral, inflates the excess by regression to the mean
(an independent reviewer found this; the single-measurement version is kept in the output for
comparison). Strata by m's estimated effect; only m ≥ 0 holds neighbours as fit as the wild type,
which is what idea 1 asks about.

| background | excess, all neutral m | m in [−0.10, −0.05) | m in [−0.05, 0) | m ≥ 0 (equally fit) |
|---|---|---|---|---|
| avGFP    | +0.030 [+0.020, +0.042] | +0.060 | +0.031 | +0.004 [−0.015, +0.021] |
| amacGFP  | +0.015 [+0.007, +0.023] | +0.020 | +0.016 | +0.010 [−0.002, +0.022] |
| cgreGFP  | +0.021 [+0.012, +0.031] | +0.058 | +0.019 | −0.020 [−0.041, −0.002] |
| ppluGFP2 | +0.013 [+0.008, +0.019] | +0.028 | +0.009 | +0.013 [+0.004, +0.024] |

(excess = P(x harmful | m) − P(x harmful | wt) − noise; base rates P(x harmful | wt) 0.12–0.22.)

* Across all neutral neighbours, mutations are harmful more often one step away from the wild type
  than in it, beyond measurement noise, in all four backgrounds. The authors saw the same pattern in
  their Fig. 3c ("local optimization of robustness").
* **The excess grows with how much m itself dims the protein**: from the [−0.05, 0) to the
  [−0.10, −0.05) stratum it rises 1.3- to 3-fold. This is the signature of a threshold (global
  epistasis): a slightly destabilised neighbour sits closer to the folding threshold.
* **Among equally fit neighbours there is no consistent effect.** ppluGFP2 keeps a small excess
  (+0.013); avGFP and amacGFP are indistinguishable from zero; cgreGFP goes the other way (−0.020).
* So the data do not show the wild type to be more robust than equally fit neighbours. The excess
  over all neutral neighbours is explained by the same threshold that makes slightly dimmer
  neighbours fragile. The model counterpart below shows that in the network model this statistic is
  not where selection for robustness would show anyway.

### T3. Doubles of two individually neutral mutations

| background | pairs | double harmful [95% CI] | noise null | excess | double non-functional |
|---|---|---|---|---|---|
| avGFP    | 6,329  | 0.030 [0.026, 0.034] | 0.012 | +0.018 | 0.0003 |
| amacGFP  | 7,345  | 0.007 [0.005, 0.009] | 0.005 | +0.003 | 0.0004 |
| cgreGFP  | 5,511  | 0.022 [0.018, 0.025] | 0.006 | +0.016 | 0.0053 |
| ppluGFP2 | 10,986 | 0.009 [0.007, 0.011] | 0.002 | +0.007 | 0.0005 |

Two effects ≥ −0.1 cannot sum below −0.3, so without noise every harmful double would be
epistatic. After subtracting the noise null (50 draws per double), the epistatic excess is 0.3–0.7%
in the robust backgrounds (amacGFP, ppluGFP2), about 1.6% in cgreGFP and 1–2% in avGFP. (For avGFP,
regression to the mean in the singles could lower it to about 0.8%.) P-D2's "< 1%" was stated for
regulatory networks, not proteins.

### T4. Harmful mutations combine synergistically at high mutational load

Fraction functional at k mutations against f₁ᵏ (independent sites): at k = 2 three backgrounds are
above the independent expectation and ppluGFP2 is just below it (0.90 vs 0.92). avGFP, cgreGFP and
ppluGFP2 fall below it from k = 4; amacGFP stays above it up to k = 5 and falls below from k = 6 (e.g. k = 6: avGFP 0.18 vs 0.58, cgreGFP 0.07 vs 0.28, amacGFP 0.50 vs
0.54, ppluGFP2 0.56 vs 0.77). This is the threshold behaviour the authors describe. It bounds
Theorem 4: the theorem is first order in U, and at several mutations per genotype the multi-mutant
landscape is not the single-mutant one.

## λ PR promoter: P-D2

P-D2 (theory/math/network_dynamics.md): pairs of harmful regulatory mutations combine
antagonistically or additively in log expression; pairs of individually neutral mutations are
rarely harmful (< 1%). Without CI the promoter should be on (lower = harmful); with CI it should be
repressed (higher = harmful). Single classes: |log10 f| > log10 1.2 and t-test p < 0.05.

| environment | pair type | n | significant | antagonistic | synergistic |
|---|---|---|---|---|---|
| no CI | harmful + harmful | 75 | 49 | 9 | 40 |
| no CI | harmful + neutral | 51 | 36 | 3 | 33 |
| with CI | harmful + harmful | 7 | 5 | 4 | 1 |
| with CI | harmful + neutral | 27 | 20 | 12 | 8 |

* **P-D2 as written fails on this dataset.** P-D2 named combinatorial promoter libraries as its
  test data, and this is one. Without CI, 40 of 49 significantly epistatic harmful pairs are
  synergistic (median log epistasis −0.13). With the authors' own FDR-corrected tests it is 42
  synergistic against 13 antagonistic. The 75 pairs reuse 60 distinct single mutants (one in 7
  pairs), so they are not independent; a subset in which each single mutant appears at most once
  gives 16 synergistic against 3 antagonistic (binomial p = 0.004). This is not a floor effect: the
  doubles' median expression is 0.12 of wild type, far above the lowest measured (0.008); a floor
  would push toward antagonism; and the synergy persists among doubles above 0.2 of wild type (12
  synergistic, 6 antagonistic). Our single-mutant tests treat the wild type as exact, which makes
  them somewhat anti-conservative; the authors' tests give the same picture.
* With CI the harmful pairs lean antagonistic (4 of 5 by either test), but five pairs are too few
  to conclude anything.
* **Neutral pairs.** Without CI, all eight "neutral" singles are 0.83–1.08 of wild type, just
  inside the 1.2-fold cut; six of the eight doubles fall below the cut, but only three are
  significantly worse than the product of the singles, and only one dramatically (0.016 of wild
  type). With CI, 6 of 22 neutral+neutral doubles are harmful, and all six are significantly worse
  than the product: 2.1–5.5 times wild-type expression from singles of 0.63–1.18. Noisy singles
  (coefficient of variation 0.12–0.73) cannot produce a 5.5-fold double, so this cuts against
  P-D2's "< 1%" clause, at least for the repressed state.
* With CI, calling lower expression "beneficial" treats promoter-weakening mutations as good; for a
  switch, fitness should combine both environments. We report the environments separately.
* **Why it fails, and a revised hypothesis stated after the fact.** Both mutations sit in one 50-bp
  element whose binding energies add and whose expression is a sigmoid of energy (Lagator et al.'s
  explanation of the synergy). The model's Boolean output is the step-function limit of that sigmoid: a
  second hit to a gene that is already switched cannot add harm, so within one element the model predicts
  antagonism, and the data contradict it. The cause is graded expression, which the model lacks. A
  revised hypothesis, H-D2′ (harmful mutations in the regulation of *different* genes do not combine
  synergistically), is post hoc; Kemble et al. 2020 below is consistent with it but does not test it.

## Two promoters (Kemble et al. 2020): harmful pairs across genes

Every double combines a mutation in the araA promoter with one in the araB promoter: two genes, but one
phenotype (flux through the pathway), and no regulation between them. Classes per environment:
harmful = Frel < −0.01 with CI < 0, or Frel = −∞; neutral = |Frel| < 0.01; beneficial = Frel > 0.01 with
CI > 0 (sensitivity: 0.005 and 0.02). Epistasis ε = F_AB − F_A − F_B (multiplicative null, as for λ PR),
SE from the CI half-widths (upper half where the lower bound is −∞). The wild type is not at an optimum in
any environment: most singles are beneficial in Env1 (63 of 72) and Env3 (47); in Env2 AraA limits flux,
so most mutations, which lower expression, are harmful (35 harmful, 33 neutral, all neutral ones in araB,
4 beneficial).

| env | harmful alleles araA / araB | harmful pairs (finite) | significant antag / syn | with SE × 1.9 | censored doubles | mean ε [allele bootstrap] | t-test over araB alleles, one-sided p |
|---|---|---|---|---|---|---|---|
| Env1* | 3 / 4 | 12 (10) | 7 / 0 | 4 / 0 | 2 | +0.067 [+0.027, +0.140] | 0.04 |
| Env1 | 3 / 4 | 12 (4) | 1 / 0 | 1 / 0 | 2, plus 6 pairs with a −∞ single | +0.023 | 0.12 |
| Env2 | 32 / 3 | 96 (96) | 56 / 0 | 37 / 0 | 0 | +0.029 [+0.008, +0.068] | 0.13 |
| Env3 | 18 / 5 | 90 (88) | 60 / 0 | 41 / 0 | 2 | +0.049 [+0.021, +0.077] | 0.018 |
| EnvNoAra | 3 / 3 | 9 (9) | 2 / 1 | 1 / 0 | 0 | +0.024 [−0.009, +0.063] | 0.13 |

* **Our analysis matches the authors'.** With "harmful" = CI < 0 (any size), the antagonistic share is
  1/1, 131/132 and 60/60 in Env1–3, against the paper's 100%, 97% and 98%.
* **No significantly synergistic harmful pair in any arabinose environment**, at any threshold, with
  SEs inflated 1.9-fold, or using the wider side of each CI (review C). The censored doubles do not change
  this: none is significantly worse than additive, though in Env1 and Env1* one each has a synergistic
  point estimate (below detection while the additive prediction is above it). They are all pairs of two
  expression-raising mutations (the toxic, overshoot regime), and their epistasis cannot be estimated.
  The control without arabinose has one synergistic pair of three significant.
* **The evidence is narrower than the pair counts.** The design is a full factorial, and harmful araB
  alleles are few (3 in Env2, 5 in Env3). With araB alleles as the units, mean antagonism is supported in
  Env3 (one-sided p = 0.018; crossed random-effects model, review C: p = 0.016) but not in Env2 (p = 0.13;
  REML 0.14), where it comes mainly from one allele, A4C (mean ε +0.068 against +0.009 and +0.011 for C11A
  and G7T, which only just pass the threshold; at threshold 0.02 the Env2 set is A4C alone). Matchings
  that use each allele once give 3 and 5 antagonistic pairs, none synergistic (one-sided sign test 0.12 and
  0.03; n is capped by the number of araB alleles). Env2 and Env3 share alleles.
* **Direction of harm.** Only one harmful araB allele (A4C) lowers AraB. So loss × loss pairs (32 in Env2,
  15 in Env3) all involve A4C; the rest combine an araA mutation that lowers AraA with an araB mutation
  that *raises* AraB (harmful through expression cost or overshoot), and in Env1/Env1*/EnvNoAra every
  harmful allele raises expression.
* **Masking.** Taken literally, a minority of doubles are no worse than the worse single (26 of 96 in
  Env2, 33 of 88 in Env3); most are not *significantly* worse (72 of 96, 76 of 88). Masking is strongest
  when an araA loss is paired with an araB increase (59 of 64 in Env2: once AraA is gone the AraB level
  hardly matters), weaker for loss × loss (13 of 32). The lowest finite fitness is a detection limit in
  Env1, Env1* and Env3, not a biological floor; only Env2 shows a plateau (growth on casamino acids).
* **The CIs are too narrow.** Env1 and Env1* (same inducers, separate competitions) agree (correlation of ε
  0.954; 962 of 962 pairs significant in both have the same sign), but the differences are 1.9 times the
  combined SE. Part of this is a scale difference between runs (effects 1.3 times larger in Env1); after
  removing it the excess is 1.2–1.5 times, depending on how the scaling is handled. The 1.9× column is
  therefore a conservative check, and applying the Env1 calibration to Env2/Env3 is an assumption.
* **Neutral pairs.** At |Frel| < 0.01 the only neutral pair is in the no-arabinose control. At < 0.02, 0 of
  35 (Env2) and 0 of 21 (Env3) neutral pairs are harmful, but the Env2 pairs all share one araA allele
  (C11A) and the bounds (8% and 13%, assuming independent pairs) are far above 1%. In Env3, 17 of the 20
  significantly epistatic neutral pairs are synergistic (median ε −0.020): they get worse together, just not
  past the threshold.
* **Neutral modifiers.** In Env2, the 33 neutral araB mutations change the effect of harmful araA mutations
  in both directions (224 of 1,056 significant: 144 aggravate, 80 relieve; with SE × 1.9, 11 and 16).
* **Contrary or unrelated features.** The paper reports sign epistasis in 31%, 17% and 34% of significant
  interactions (about 28%, 7% and 28% of all pairs), against at most 0.2% of pairs in the network model
  (theory/math/network_dynamics.md §3.5); it arises from the flux optimum (ribulose-5-phosphate
  toxicity). Epistasis changes sign between environments for more than 20% of pairs.

**What this means for P-D2 (reviews C and D).** Kemble is *consistent* with "harmful mutations in the
regulation of different genes do not combine synergistically", but it is not a test of the network model:

1. The antagonism has a generic explanation: two enzymes feeding one flux, mapped to fitness with a
   loss-of-function plateau and an optimum (metabolic control theory; Bateson-type masking; the authors'
   own model, Data S2). Any model with a shared output and a floor predicts it.
2. In the network model, two harmful mutations in *different* key genes add up (Proposition 9: ε = 0);
   antagonism there comes from network collapse ("you cannot shut down twice"). Kemble's two genes share
   one output, which corresponds to the collapse case, not to the different-gene case.
3. The 97–98% antagonism was published before we looked, and the restriction to different genes was
   chosen after P-D2 failed on λ PR. It is a post-hoc hypothesis (H-D2′), not a confirmed prediction.
4. A real test needs within-element and between-gene pairs in one system with one phenotype, and genes
   with separate outputs.

## Model counterpart of T2 and T3

`sim_neighbour_test.py` (revised after review B). Clonal populations evolved from an optimal genotype for
T = 5000/μ generations (n 10, target 1100110011, s 5, p 1). From each of 5 runs per condition, 8 optimal
genotypes are sampled at each of 0.6, 0.7, 0.8, 0.9 and 1.0 T (40 per run). Each is compared with the same
genotype moved by a 10,000-step neutral walk, which samples the uniform distribution on the neutral set
(the weak-mutation null). All single and double mutants are evaluated exactly, weighted by the mutation
model; mutating the same site twice is excluded, as in the GFP pairs. Bits 6 is added because at bits 10
almost every mutation of an evolved genotype is neutral, which leaves little room for D to be negative.
Output: `results/realdata/sim/analysis_sim.txt`.

| bits | N | μ | NU | distinct / 40 | ν evolved | ν null | D evolved | D null | Drel evolved | Drel null | NN evolved | NN null | NNrel evolved | NNrel null |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 10 | 500 | 0.2  | 100 | 39.2 | 0.991 (0.001) | 0.957 (0.005) | +0.0004 (0.0002) | +0.0000 (0.0007) | 0.064 (0.017) | 0.168 (0.034) | 0.0008 | 0.0050 | 0.075 | 0.215 |
| 10 | 50  | 0.02 | 1   | 18.6 | 0.973 (0.009) | 0.958 (0.004) | −0.0003 (0.0014) | +0.0006 (0.0008) | 0.113 (0.056) | 0.159 (0.033) | 0.0020 | 0.0052 | 0.145 | 0.204 |
| 10 | 500 | 0.02 | 10  | 35.6 | 0.978 (0.008) | 0.969 (0.005) | −0.0008 (0.0008) | +0.0012 (0.0006) | 0.113 (0.045) | 0.143 (0.029) | 0.0030 | 0.0044 | 0.160 | 0.182 |
| 6  | 500 | 0.2  | 100 | 39.4 | 0.979 (0.001) | 0.915 (0.007) | +0.0013 (0.0004) | −0.0004 (0.0007) | 0.109 (0.026) | 0.106 (0.021) | 0.0021 | 0.0084 | 0.134 | 0.171 |

D = P(x harmful | neutral neighbour m) − P(x harmful | genotype); Drel = D / P(x harmful | genotype), averaged
over genotypes; NN = P(a double of two neutral mutations is harmful); NNrel = NN / (1 − ν). Mean (SE over the 5
runs); "distinct" counts different genotypes among the 40 sampled per run, so the effective sample is smaller
than 200 per condition, much smaller at N 50.

* **The T2 statistic does not detect idea 1 in the model.** Where selection has clearly made populations
  more robust (ν 0.991 against 0.957 at bits 10, NU 100; 0.979 against 0.915 at bits 6), the absolute
  difference D is at most +0.0013, against +0.013 to +0.030 over all neutral neighbours in the GFPs. Relative to the
  genotype's own harmful rate, the evolved genotypes' neighbours are *less* worse than in the null (Drel
  0.06 against 0.17 at bits 10, NU 100), and equal at bits 6 (0.109 against 0.106). Drel is positive even
  in the null because it is a mean of ratios: genotypes with few harmful mutations have neighbours with
  relatively more (regression to the mean, as in the GFP T2 before the leave-one-out correction). Only the
  evolved − null contrast is interpretable, and it is ≤ 0.
* *Mechanism.* At equilibrium a population sits at the Perron vector of the neutral set, i.e. inside
  clusters of robust genotypes, so its neutral neighbours are about as robust as itself. A population
  merely tilted toward robust genotypes (weights ∝ e^{kν}, review B) would give Drel +0.16 to +1.3; the
  evolved values are not that. So idea 1 predicts ν above a matched null, not D > 0. The GFP data have no
  matched null (equally bright random sequences), so they cannot show idea 1's signature in this form.
* **Only the equal-fit stratum compares.** "Harmful" in the model is d ≥ 1, a fitness loss of at least 18%
  (e^{−1/5}); in the GFPs it is a 2-fold loss of fluorescence. The model has no "slightly dimmer" class: a
  neutral mutation is exactly neutral. The GFP excess that grows with how much the neighbour dims the
  protein (the threshold signature) has no counterpart here. In the GFP stratum m ≥ 0 the excess is
  −0.020 to +0.013, the same order as the model's D.
* **P-D2's second clause holds in the model in these conditions:** a double of two neutral mutations is
  harmful in 0.08–0.30% of cases in evolved genotypes, 0.44–0.84% in the null, both below 1%. Relative to
  the single-mutant harmful rate, NNrel is 0.08–0.16 evolved and 0.17–0.22 null: selection for robustness
  also lowers hidden pairwise harm. This depends on parameters: at bits 4 the null rate is 1.4% (review
  B), so the "< 1%" threshold is not a general prediction of the model. The noise-corrected GFP excess is
  0.3% in amacGFP and 0.7% in ppluGFP2, within the model's range; avGFP (1–2%) and cgreGFP (1.6%) are above it.
* The earlier version of this section (one snapshot, 20 genotypes) reported that evolved and null ν were
  equal at NU = 10. That was snapshot luck: here 0.978 against 0.969, and the idea-1 equilibrium runs give
  Δν 0.027 (theory §2.3).

## Yeast double deletions (Costanzo et al. 2016): harmful mutations in different genes (Prop. 9)

`analyze_costanzo.py`, output `results/realdata/analysis_costanzo.txt`. Data File S1 (pair-wise SGA
data: single-mutant fitness f_a, f_b, double-mutant fitness f_ab, ε = f_ab − f_a f_b and its P value) and
S12 (protein complex standard), Costanzo et al. 2016, Science 353:aaf1420, doi:10.1126/science.aaf1420.
Harmful: SMF < 0.8 (about 2.7 SD below wild type; results barely change at 0.7 or 0.9); neutral: SMF ≥ 0.95.
Calls: P < 0.05 and |ε| > 0.08 (the paper's intermediate cut-off). Unit: the measurement, with a bootstrap
over genes; same-complex CIs resample complexes. Primary set: NxN (deletion × deletion), the complete
losses Prop. 9 is about. Revised after an independent review (the first version collapsed repeated
measurements with a majority rule that biased the rates, pooled temperature-sensitive alleles with
deletions, and had no baseline).

NxN, pairs not sharing a complex:

| stratum | measurements | median ε | SD ε | P(neg) | P(pos) | negative share of calls [95% CI] | median ε_add | P(ε_add > 0.08) |
|---|---|---|---|---|---|---|---|---|
| neutral × neutral | 5,819,680 | −0.002 | 0.035 | 0.010 | 0.007 | 0.60 [0.59, 0.61] | −0.002 | 0.01 |
| harmful × neutral | 1,501,033 | −0.002 | 0.048 | 0.033 | 0.018 | 0.65 [0.64, 0.66] | −0.003 | 0.03 |
| harmful × harmful | 78,650 | −0.003 | 0.075 | 0.102 | 0.065 | 0.61 [0.59, 0.63] | +0.107 | 0.63 |

(ε_add = f_ab − f_a − f_b + 1, the null of additivity in f itself.)

* **On the multiplicative scale (additive in log fitness, the counterpart of the model's additivity in d
  under w = e^{−d/s}) harmful pairs in different modules are centred on zero, exactly like neutral pairs**
  (median ε −0.003 vs −0.002). Significant interactions are more frequent (17% vs 1.7%) because ε spreads
  more (SD 0.075 vs 0.035), but their sign balance is the same as in neutral pairs (61% vs 60% negative).
  ExN and ExE give the same picture (63% and 60% negative; baselines 60% and 56%).
* **The fraction of truly additive pairs cannot be estimated.** Two measurements of the same gene pair
  correlate at only 0.42 (14,278 pairs; noise SD 0.059, true-ε SD about 0.050); a significant call recurs
  in 33% (negative) and 24% (positive) of repeats. A world with ε = 0 everywhere and this noise would put
  about 9% of measurements beyond each ±0.08. So "84% not significant" is lack of power, not evidence of
  additivity, and the ~10% negative calls are not evidence of synergy beyond the baseline.
* **The verdict depends on the fitness scale.** If SGA fitness is read as a growth-rate ratio (a Malthusian
  quantity), additivity of log fitness per generation corresponds to additivity of f itself. On that scale
  the same pairs are mostly antagonistic (median ε_add +0.107; 63% above +0.08, 3% below −0.08). Colony
  size is not exactly either scale.
* **Shared module, complete losses: antagonism (masking).** NxN pairs in the same non-essential complex: 26%
  positive [17, 46] vs 6% negative [4, 14] (44 complexes; median ε +0.041). This is Prop. 9's collapse case
  ("you cannot shut down twice").
* **Shared module, partial losses: synergy.** Temperature-sensitive alleles (hypomorphs) within essential
  complexes: ExE 68% negative [59, 81] vs 1% positive (55 complexes); ExN 53% vs 5% (26 complexes). Two
  partial losses in one essential machine combine synergistically. This is graded loss of function, like
  the λ PR synergy within one element, and lies outside the Boolean model (a gene is on or off).
* **What this means for Prop. 9 and the model's "no synergy at p = 1".**
  1. Between modules, the data are consistent with additivity in log fitness on average, but cannot say
     how many pairs are additive.
  2. "No synergy" is not supported on the multiplicative scale: about 10% of harmful pairs are called
     synergistic, at the same sign ratio as neutral pairs; on the additive-f scale it holds (3%).
  3. The model's random networks predict mostly antagonism for harmful pairs (98% of del × del pairs,
     `theory/math/network_dynamics.md`); evolved networks with recombination mostly zero. Yeast between
     modules looks like the second on the log scale and like the first on the additive scale.
  4. Within a module, complete losses mask each other as the collapse mechanism predicts; partial losses
     are synergistic, which the model cannot represent.
* Caveats: gene deletions, not regulatory mutations; most gene pairs have no regulatory link; the reported
  P values are anti-conservative across repeated measurements (implied SE median 0.024 vs replicate noise
  0.059; review). Known patterns, from memory and not checked here: positive interactions within
  non-essential complexes and negative within essential ones were reported by Baryshnikova et al. 2010 and
  Costanzo et al. 2010/2016; Jasnos & Korona 2007 and He et al. 2010 reported prevalent positive epistasis
  among deleterious deletions with other assays.

## Native promoter fragments vs random sequences (Vaishnav et al. 2022): idea 1, P9

`analyze_vaishnav.py`, output `results/realdata/analysis_vaishnav.txt`. GEO GSE163045, file
`GSE163045_MolEvol_seq_data_SCUra_only.splitByOrigID.meanEL.min100Reads.txt.gz` (Vaishnav et al. 2022,
Nature 603:455, doi:10.1038/s41586-022-04506-6): one test library measured in defined medium (SC-Ura), one
expression value (EL) per sequence, about 100 cells per sequence, no replicates. All classes share the same
flanks and experiment. Revised after an independent review.

P9 (idea 1): sequences that evolved under stabilizing selection on expression should have fewer mutations
of large effect than random sequences of the same expression. Robustness of a sequence = fraction of its
single-base mutants with |ΔEL| < τ. Comparisons are matched on the parent's EL (8 strata; robustness rises
steeply with EL near the top of the range) with a cluster bootstrap over parents.

| class | parents | mutants | parent GC | P(\|ΔEL\| ≥ 1) | P(ΔEL ≤ −1) |
|---|---|---|---|---|---|
| native 80-bp fragments | 160 | 2,832 | 0.40 | 0.210 | 0.109 |
| random, one mutant each (rand1) | 936 | 936 | 0.50 | 0.190 | 0.085 |
| random, unselected start points (ED0), ~18 each | 136 | 2,388 | 0.51 | 0.170 | 0.088 |
| designed robust (SC-Ura) | 99 | 1,887 | 0.50 | 0.108 | 0.060 |
| designed fragile (SC-Ura) | 129 | 2,385 | 0.51 | 0.255 | 0.125 |

* **The assay detects robustness.** The authors' model-designed robust sequences have fewer non-robust
  mutants than fragile ones (EL-matched 0.108 vs 0.232, difference −0.124 [−0.153, −0.095]) and than their
  own random start points (−0.064 [−0.094, −0.036]).
* **Native fragments are not more robust than random sequences of matched expression.** EL-matched, the
  natives' non-robust fraction is *higher*: +0.033 [+0.007, +0.058] against rand1 + ED0. This excess is
  explained by their AT-richness: in a regression with a cubic in parent EL and parent GC, the native
  effect is −0.001 [−0.034, +0.026] (GC slope −0.024 per 0.1 GC; AT-rich random sequences are equally
  fragile). The same holds for large decreases (−0.023 [−0.046, −0.001] after GC).
* **What can be excluded:** a native advantage larger than about 0.03 in the non-robust fraction, i.e.
  about 20% of its value (0.18), or about half of what the designed robust sequences achieve.
* **Heterogeneity among parents is generic.** Raw dispersion of per-parent robustness is higher in natives
  (χ²/df 2.1 vs 1.3 in ED0 random, τ = 1), but after removing each parent's own measurement shift
  (centring on the leave-one-out median of its other mutants) it is similar (1.5 vs 1.3; τ = 0.5: 1.4 vs
  1.4). Robustness varies among equally expressed sequences (Theorem 4's premise), natives or not.
* **Interpretation.** This is weak evidence against P9, not a refutation:
  1. 80-bp tiles in a reporter are not the phenotype selection acted on (full promoter, nucleosomes,
     distance to the start site); robustness is measured around the tile's reporter expression, not around
     the native expression level.
  2. Selected robustness on neutral networks needs large N·u (van Nimwegen et al. 1999; theory §2.3:
     Δν rises with NU). For one yeast promoter N·u per sequence is probably ≤ 1 (estimate, not checked),
     where the theory predicts little selected robustness.
  3. A better test in these data: natives of genes with stabilizing-selection signatures against the rest
     (Vaishnav et al. used model predictions for that contrast). Not done.
* Novelty: Vaishnav et al. reported model-predicted robustness by gene class and validated designed robust
  and fragile sequences; whether they compared measured natives with random sequences is not checked.
