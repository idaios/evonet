# Manuscript skeleton (working draft, 2026-12-27)

Status: outline. Every result below is already in `summarizer.md` (H1-H13), `theory/theory.md`,
`experiments/paper2024/FINDINGS.md` or `experiments/realdata/FINDINGS.md`. Items marked **[TODO]** are not done.
Figure numbers are provisional.

## Working title

Options:
1. *Equal fitness, unequal futures: mutational neighbourhoods and fitness transmission in evolving gene regulatory networks*
2. *When equally fit genotypes are not equivalent: theory and tests in a gene regulatory network model*

Authors: Papadadonakis, Kioukis, Karageorgiou, [...], Pavlidis **[TODO: author list and order]**

## Abstract (draft, ~200 words)

Population-genetic models usually treat genotypes of equal fitness as equivalent. In a genotype-phenotype map such as a
gene regulatory network (GRN), however, equally fit genotypes can differ in what their mutants and offspring look like. We
ask when this matters, using EvoNET 2.0, a rewritten and tested version of the EvoNET simulator, together with exact
theory and public experimental data. When mutation is rare, populations have no preference among equally fit genotypes.
When populations carry mutants, they concentrate on genotypes with fewer harmful neighbours, by an amount we predict
without free parameters in large populations. The number of harmful neighbours matters at first order in the mutation
rate, their mildness only at second order. In adapting populations, genotypes with more routes to higher fitness are
depleted, because survivors are those that have not yet found an exit. A transmission ("spine") formula predicts long-term
contributions and the outcome of competitions between equally fit clones. The network's main benefit is a much lower
mutational load. Experimental data agree in part: equally functional GFP proteins differ in robustness, and harmful
deletions in different yeast genes combine additively on average; but native yeast promoter fragments are not more robust
than random sequences of matched expression, and graded loss within one element produces synergy the Boolean model lacks.

## 1. Introduction (outline)

1. Fitness is measured on phenotypes; selection acts through a genotype-phenotype map. Neutral networks and robustness
   in GRN models (Wagner; Ciliberti et al. 2007; van Nimwegen et al. 1999; Wilke et al. 2001; Azevedo et al. 2006).
2. Two ways equally fit genotypes can differ: their mutational neighbourhood (idea 1) and how well fitness is passed to
   offspring (idea 2). Link to reproductive value (Smerlak 2021) and the Price equation with transmission (Frank 2012).
3. EvoNET (Papadadonakis et al. 2024) showed stepwise adaptation, exploration of many networks under selection, and
   buffering of mutations by the network. Here we extend it: version 2, theory, and real-data tests.
4. Questions of this paper (one sentence each, mapping to the Results sections).

## 2. Results

### 2.1 EvoNET 2.0 and the 2024 results (H1)
- Short paragraph: rewrite with tests; the four 2024 results that hold; Fig. 6 as lower load.
- Text: `paper2/revisiting_2024.md` (main text part). Start-dependent results go to Supplementary Table S_R.
- **Fig. 1** (A) model schematic: cis/trans regions, attractor, fitness. (B) Fig. 6 revisited: mean fitness after the
  optimum with and without the network, against e^(-mu).

### 2.2 The network map: neutrality, effects and epistasis (H2, H11 model part)
- 95.7% of mutations of random optimal genotypes are neutral; 99.2-99.4% for evolved optima.
- P(fitness changes) scales roughly as 1/(b-1) with binding-site length (n = 10 only).
- Bimodal distribution of effects: loss of one gene or collapse of the network.
- Harmful pairs at p = 1: >= 94% antagonistic or additive; synergy needs p > 1 (Proposition 9, prediction P-E1).
- Neutral doubles rarely harmful (0.08-0.84% at b 6 and 10; 1.4% at b 4).
- Equilibrium mean fitness predicted 0.9843, observed 0.9841, no free parameter.
- **Fig. 2** (A) P(fitness changes) against b. (B) distribution of fitness effects. (C) epistasis of harmful pairs.

### 2.3 Equal fitness is not equal: selection on neighbourhoods at equilibrium (H3, H4, H5)
- Weak mutation: no preference (Theorem 1; Sella & Hirsh 2005); first correction Delta nu ~ 0.01 NU.
- With mutants present: population minus neutral-walk null, Delta nu = 0.011-0.038; parameter-free prediction at
  N 500 (neutrality 0.990 vs 0.992; mean fitness 0.99822 vs 0.99840). Fails at N 50 (drift load).
- Recombination adds 0.002-0.011 at NU >= 10.
- Count beats mildness (Theorem 4); two-place model; variance cost at finite N.
- **Fig. 3** (A) Delta nu against NU, clonal and crossover, N 50 and 500, with prediction. (B) two-place model: share of
  the milder place against N and U.
- **[TODO]** resolve Delta nu at N 50, NU 1 (0.011 here vs 0.027 in the math note) before submission.
- **[TODO, optional]** tU clock test (Proposition 3.2) from random optimal starts.

### 2.4 Adapting populations: survivors have fewer exits (H6)
- P(better mutant), population minus null, negative in every condition with N mu <= 5 (q <= 3e-4); mixed at 50;
  ~0 at 500. Two-step routes depleted likewise.
- **Fig. 4** population minus null in P(better mutant) across the N x mu grid.

### 2.5 Fitness transmission predicts who wins (H7, H8)
- Spine formula: one deleterious allele, predicted 0.197/0.380/0.551/0.711 vs observed 0.194/0.385/0.549/0.700.
- Competitions between equally fit networks: share of the clone with milder but more harmful mutations falls 0.502 ->
  0.159 over 100 generations (predicted 0.504 -> 0.159; r = 0.99 over 16 pairs).
- Fragility is inherited; recombination limits it (quantitative test inconclusive -> supplement, or **[TODO]** rerun).
- **Fig. 5** (A) predicted vs observed long-term contribution. (B) competition time courses with predictions.

### 2.6 Tests against experimental data (H9-H13)
One paragraph per dataset, each ending with what it does and does not test.
- GFP orthologues (Gonzalez Somermeyer et al. 2022): robustness differs among equally functional backgrounds (nu
  0.742-0.898); the wild-type-vs-neighbours statistic cannot detect idea 1 even in the model.
- lambda PR (Lagator et al. 2017): harmful pairs within one element mostly synergistic (40/49): graded loss, outside a
  Boolean model.
- araA x araB (Kemble et al. 2020) and yeast double deletions (Costanzo et al. 2016): between genes, no excess synergy;
  yeast harmful pairs centred on additivity in log fitness (median eps -0.003, as neutral pairs), with masking inside a
  complex and synergy for partial losses in essential complexes. Noise (r = 0.42 between replicates) and fitness scale
  limit the test.
- Yeast promoters (Vaishnav et al. 2022): assay detects designed robustness (-0.124); native fragments not more robust
  than random ones of matched expression (-0.001 [-0.034, +0.026] after GC).
- **Fig. 6** (A) GFP nu per background. (B) epistasis of harmful pairs: lambda PR, Kemble, Costanzo, model, on one
  axis. (C) Vaishnav: non-robust fraction, designed robust / fragile / native / random.
- **Table 1** summary of predictions vs data (P-D2, Prop. 9, P9, H11): prediction, dataset, result, verdict.

## 3. Discussion (points)
1. Main message: selection on equally fit genotypes is real but small, set mainly by the number of harmful neighbours,
   and predictable at large N.
2. Practical rules for modellers (from `summarizer.md` section 7): neutral-walk null; report load separately from speed;
   genotype-level spine formula; neighbour statistic is not diagnostic.
3. Limits: Boolean output (no graded expression); finite-N theory missing; predictions tested on the same simulator.
4. What real data can and cannot show yet; promoter result as weak evidence against P9 (out of context; N u <= 1).
5. Proposed experiments: long competitions under mutagenesis (prediction: milder clone ahead early, the one with fewer
   harmful mutations ahead later; cf. Sanjuan et al. 2007); promoters of genes under stabilizing selection.

## 4. Methods (sections)
1. EvoNET 2.0: model, mutation kernel, fitness, recombination; changes from version 1 (README).
2. Theory: kernels, Perron vectors, spine formula (pointers to `theory/math/*.md`; full proofs in Supplementary Text).
3. Simulation designs: equilibrium runs, shift grid, transmission grid, competitions; replicates and seeds.
4. Real-data analyses: one subsection per dataset (sources, filters, nulls, bootstrap).
5. Statistics: tests, multiple-testing corrections, confidence intervals.
6. Code and data availability: GitHub + Zenodo release of v2; `experiments/realdata/fetch_data.sh`.

## Supplement
- Supplementary Text: proofs (Theorems 1-6, Propositions).
- Supplementary Table S_R: 2024 results that depend on the initial population (`paper2/revisiting_2024.md`).
- Supplementary figures: fragility regression (H8); neutral doubles (H11); Costanzo strata and same-complex table;
  Vaishnav regression and dispersion; v2 vs v1 speed and the control-bit rate.

## Before submission [TODO]
- Make the figures (none drawn yet).
- Resolve the Delta nu disagreement at N 50, NU 1.
- Decide whether to include optional analyses: tU clock, P7 (shift), P-E1 (p = 2), Papkou sign epistasis.
- Independent review of the full draft.
- Target journal **[TODO]** (e.g. Genetics, PLoS Comput Biol, Evolution, J R Soc Interface).
