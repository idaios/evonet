# evonet, second paper: summary of results (2026-12-25)

**Project:** `idaios/evonet`, branch `rewrite` (`/mnt/storage/Projects/evonet`). Simulations of gene regulatory network (GRN) evolution, mathematical theory, and tests against public experimental data. **Detailed results:**
- `theory/theory.md`: all theory results and their status.
- `theory/math/idea1_neighbourhoods.md`, `theory/math/idea2_transmission.md`, `theory/math/network_dynamics.md`: proofs.
- `experiments/paper2024/FINDINGS.md`: reruns of the 2024 paper.
- `experiments/realdata/FINDINGS.md`: real-data tests.
- `README.md` ("Changes from the legacy code"): code bugs.

Raw outputs are in `results/` (not tracked by git).

## 1. Why this research
1. Evolution acts on genotypes, but fitness is measured on phenotypes. Between them sits a genotype–phenotype map, here a GRN.
2. Population-genetic models usually assume that genotypes of equal fitness are equivalent, and that an individual's fitness is what matters for its future.
3. This may fail. Two genotypes of equal fitness can differ in what their mutants and offspring look like. Then selection could act on the neighbourhood of a genotype (idea 1) or on how well fitness is passed on (idea 2), not only on fitness itself.
4. If so, predictions of adaptation speed, mutational load and competition outcomes based on fitness alone would be wrong. Published results from GRN models (including our 2024 paper) could be misread.

**Aim:** to find out, in a GRN model and in real data, when genotypes of equal fitness differ in evolutionary success, and why.

## 2. Definitions
- **GRN model (evonet).**
  - Each of n genes has a cis region (R1) and a trans region (R2) of b bits each. The genome length is L = 2nb.
  - Gene j acts on gene i with strength ± (number of shared binding bits). The sign is set by gene j's control bit.
  - Genes switch on or off until a fixed point or a cycle (the attractor) is reached.
  - The default setting used here is n = 10, b = 10, target 1100110011.
- **Fitness.** w = exp(−d^p/s), where d is the number of key genes whose attractor state differs from the target. Here p = 1 and s = 5 unless stated.
- **Mutation.** Each offspring receives a Poisson(U) number of bit flips (U = μ in evonet). A control bit is hit with probability p_ctrl = 0.01.
- **Neutrality ν(g).** The probability that a random single mutation of genotype g leaves fitness unchanged. Its complement 1 − ν is the deleterious (harmful) rate.
- **Neutral set / plateau.** The genotypes of equal fitness connected by single neutral mutations.
- **Null (neutral walk).** The same genotype moved by 10,000 neutral steps. This samples the plateau uniformly, which is where weak-mutation theory places a population. "Population − null" measures selection for neighbourhood.
- **NU.** Population size × mutation rate. It is the number of new mutations per generation in the population.
- **Epistasis ε.** The fitness of a double mutant minus the sum of the single effects (log scale).
  - Antagonistic (ε > 0): the double is less bad than expected.
  - Synergistic (ε < 0): the double is worse than expected.
- **Sign epistasis.** A mutation that is beneficial in one background and harmful in another.
- **Spine formula.** c_k = E[∏ w(G_t)/w̄_t]: the expected number of descendants after k generations, as a product of relative fitnesses along one random line of descent.
- **Fragility.** How much less fit a genotype's offspring are than the genotype itself, among genotypes of equal fitness.
- **Corrected definition.** The mutation kernel is e^{U(K−I)} (Poisson), not (1−U)I + UK. The early form of Result 1b was correct only for the latter; the corrected form adds +½ to Φ (`theory/theory.md` §2.2).

## 3. Hypotheses, methods and answers
Each point: hypothesis (H), method (M), answer (A). "Published" marks what was already known.

**H1. The 2024 EvoNET results (PeerJ 12:e17918) are reproducible and support their interpretations.**
- **M.** Code review of the archived Zenodo code (`legacy/`). A rewrite with tests (v2). 5,740 reruns of the figures, with the archived code and v2, from the paper's described start and from the start file of the archived scripts (`experiments/paper2024/FINDINGS.md`).
- **A.** Partly.
  1. The archived code has bugs that change the biology:
     - uninitialised individuals;
     - the control bit flips one way only;
     - out-of-range gene index;
     - broken row-swapping recombination;
     - different fitness functions for the two models compared in Fig. 6 (`README.md`).
  2. The figure-by-figure outcome:
     - Fig. 2 reproduces only from the paper start.
     - Fig. 4 reproduces only from the script start.
     - Fig. 5 does not reproduce (open neutral genes ≈ 0.02, not 4.3).
     - Fig. 3 gives fewer networks per plateau (3 and 6, not 14).
  3. Fig. 6 numbers reproduce, but the interpretation does not hold. With one fitness function for both models, the GRN still reaches mean fitness 0.95 later (2,493 against 128 generations at μ 0.05). The model without a GRN reaches the optimum first at every μ (84–112 against 1,470–2,540 generations). The GRN's advantage is lower load (mean fitness 0.9994–0.9996 against e^{−μ}), not faster adaptation. *(revised, review Dec 2026)* Most of that is genome size (μ is per genome; 600 sites against 10). At the same rate per site (μ/60) the load is 2.3–3.2 times lower with the GRN (0.0004–0.0006 against 0.0009–0.0017): about 1.4-fold from network structure and about 2-fold from selection (harmful share 0.52–0.63% evolved, 1.14–1.22% neutral-walk null, 1.67% direct). The direct model still reaches 0.95 first (`experiments/paper2024/FINDINGS.md`).
- **Published:** the 2024 paper. **New:** the bugs, the dependence on the start file, and the load explanation of Fig. 6.
- **Caveat:** 20–30 replicates per condition (100 for Fig. 6) against the paper's 100. Seeds, start files and some parameters were not stated in the paper.

**H2. The GRN map makes most mutations neutral; neutrality grows with binding-site length; harmful mutations do not combine synergistically at p = 1.**
- **M.** 400 random genotypes per b, all single mutants (`theory/theory.md` §1). An independent re-implementation agrees with `grn.c` on 60,000 genotypes (`theory/math/network_dynamics.md`).
- **A.** Yes, with limits.
  1. P(fitness changes) falls from 0.104 (b 3) to 0.014 (b 31). P × (b−1) ranges from 0.21 to 0.41, not a constant (about 0.28 in the middle of the range). This was tested at n = 10 only.
  2. 95.7% of mutations of random optimal genotypes are neutral; for evolved optima it is 99.2–99.4%.
  3. The distribution of fitness effects is bimodal: loss of one gene, or collapse of the network.
  4. 97–98% of harmful pairs are antagonistic or additive at p = 1. Synergy is rare (2.0–3.4% of harmful pairs, upper 95% limit 5.1%; 1000 genotypes per set, `paper2/figures/fig2.py`), not absent as first reported from 40 genotypes. Strong synergy needs p > 1 (prediction P-E1, untested).
  5. Equilibrium mean fitness is predicted as 0.9843 against 0.9841 observed, with no free parameter.
- **Published:** high neutrality of Wagner-type GRN maps (Ciliberti, Martin & Wagner 2007). **New as far as we know (checked only against the references in `theory/theory.md`):** the 1/(b−1) scaling, and that strong synergy comes from the fitness function while the network itself gives only rare synergy (Proposition 9).
- **Caveat:** one network size (n = 10). The scaling argument is heuristic.

**H3 (idea 1, weak mutation). When NU → 0, a population has no preference among places of equal fitness.**
- **M.** Proof for the Moran model (`theory/math/idea1_neighbourhoods.md`, Theorem 1).
- **A.** Yes (derived). The stationary distribution depends only on fitness. The first correction is Δν ≈ 0.01·NU on evonet's optimum.
- **Published:** Sella & Hirsh 2005 (PNAS). **New:** the first-order correction for evonet, and the use of the neutral walk as the matching null.
- **Caveat:** an asymptotic result; real populations sit at finite NU.

**H4 (idea 1, mutation present). Populations that carry mutants concentrate on more robust genotypes of the plateau, by an amount predicted without free parameters.**
- **M.** Theory: Perron vector of the effective kernel (Result 1b, Corollary 3.4). Simulation: populations started from one evolved optimum and run for 5000/μ generations; N 50 and 500; NU 0.1–100; clonal and crossover; 10 runs each (`experiments/idea1_equilibrium.py`, table in `theory/theory.md` §2.3).
- **A.** Yes at large N; no at small N.
  1. Δν (population − null) is 0.011–0.035 clonal and 0.017–0.038 with crossover.
  2. At N 500, NU 100: neutrality 0.990 against 0.992 predicted; mean fitness 0.99822 against 0.99840 predicted.
  3. At N 50 the observed load exceeds the prediction at every NU: about 2× at NU 10 and up to about 10× at NU ≤ 1 (at NU 100: mean fitness 0.97889 against 0.98413). The theory leaves out drift load (`paper2/figures/fig3.py`).
  4. The prediction that Δν depends on N and U only through NU is falsified: at equal NU, N 500 is more robust than N 50 (for example −0.007, t = −2.9).
  5. Recombination raises robustness by 0.002–0.011 at NU ≥ 10.
- **Published:** van Nimwegen et al. 1999 (PNAS); Wilke et al. 2001 (Nature); Azevedo et al. 2006 (Nature). **New:** the parameter-free values for a GRN model, and the finite-N failure.
- **Caveat:**
  - The runs started near equilibrium, so the predicted tU clock is untested.
  - An unresolved disagreement: Δν at N 50, NU 1 is 0.011 ± 0.006 here and 0.027 ± 0.005 in the math note.

**H5 (idea 1, two places). Between two equally fit places, the one with fewer harmful neighbours wins at first order in U; the one with milder harmful neighbours wins only at second order.**
- **M.** Theorem 4 (σ ≈ U·Δν against U²·Δc/L). A two-place toy model (L 20, s_A 0.05, s_B 0.5), 2,000 replicates at N 100 (`theory/toy_twoplace.c`, `theory/check_twoplace.py`).
- **A.** Partly.
  1. The milder place wins only if mutants are present and N·s_A is large. With crossover the share of the milder place is 0.597–0.92.
  2. At N 100, U 0.01 the variance cost (Proposition 4.3) cancels the head start. Predicted 0.502, observed 0.496 ± 0.022.
  3. Without recombination, the simulations fall short of the large-N predictions: 0.828 observed against 0.97 at N 300, U 0.1. The variance cost at U 0.1 is not computed.
- **Published:** the general idea of survival of the flattest (Wilke et al. 2001). **New as far as we know (checked only against the references in `theory/theory.md`):** the ranking count ≫ mildness, and the finite-N variance cost.
- **Caveat:** a toy model. The toy recombines within places only, while evonet would make A × B hybrids.

**H6 (idea 1, adapting populations). "Better neighbourhood" in the sense of more routes upward is selected against.**
- **M.** Quasi-stationary distribution under strong selection and weak mutation (Result 1c; Theorem 5). Proposition 7 for environmental shifts. Grid of 36 conditions × 20 runs with shifting targets; Benjamini–Hochberg over 18 shifting conditions (pooled) and over 180 condition × phase intervals (`experiments/run_grid.py`, `experiments/analyze_phase.R`).
- **A.** Yes for Nμ ≤ 5; mixed above.
  1. Population − null in P(better mutant) is significantly negative in every condition with Nμ ≤ 5 (q ≤ 3.4·10⁻⁴).
  2. At Nμ 50 it is mixed. At Nμ 500 it is about zero or slightly positive.
  3. Two-step routes are depleted in the same conditions.
- **Published:** reproductive-value view, Smerlak 2021 (J Theor Biol). **New as far as we know (checked only against the references in `theory/theory.md`):** survivor conditioning, and the bound b_new ≤ 1 − ν_old after a shift.
- **Caveat:** the theory is for weak mutation and is extrapolated to Nμ = 50. The shift prediction P7 is untested.

**H7 (idea 2). The long-term contribution of an individual is predicted by the spine formula; among equally fit clones, the one with fewer harmful mutations wins in the long run.**
- **M.** Theorems 2 and 5 (`theory/math/idea2_transmission.md`). Transmission grid: 9 conditions × 10 runs, N 1000, 40 cohorts. Competitions: 150 optimal networks, 16 pairs, 20 competitions each (`compete.py`, `compete_timecourse.py`).
- **A.** Yes.
  1. One deleterious allele: predicted 0.197 / 0.380 / 0.551 / 0.711 against observed 0.194 / 0.385 / 0.549 / 0.700 at r 0.1 / 0.25 / 0.5 / 1, nothing fitted.
  2. Clonal class-1 cohorts: the genotype-level spine formula predicts 0.048 (0.050 before normalising to population mean 1) against 0.041 observed. The class-level formula is too high (0.14), as Theorem 4 says it must be.
  3. In conflicting pairs, the share of the network with milder but more harmful mutations falls from 0.502 to 0.159 over 100 generations (predicted 0.504 to 0.159 from the networks grown alone, Theorem 5). At t = 100 the spine formula correlates with the observed shares at r = 0.998 over the 16 pairs (0.990 over the 8 conflicting pairs).
- **Published:** Price/Fisher decomposition (Frank 2012); Haldane–Muller load. **New as far as we know (checked only against the references in `theory/theory.md`):** the spine formula for a GRN model, and the time course of who wins.
- **Caveat:**
  - The predicted short-run advantage of the milder clone (0.508) is not detected (0.503).
  - The pairs were chosen for contrast.
  - The predictions use the same simulator.

**H8 (idea 2). Fragility is inherited; recombination caps its effect at 2/r generations.**
- **M.** Exact recombination operator (Theorem 6). Regression of long-term contribution on one-step fragility (OLS and IV estimators).
- **A.** The pattern is seen; the quantitative test is inconclusive.
  1. At k = 2 the slope must be 1. Observed 0.70 ± 0.40 and 0.53 ± 0.30.
  2. A rerun with 10× offspring changed the slopes by as much as the theories differ.
  3. Recombination shrinks the fragility effect to 0.01–0.04.
- **Published / New:** the operator is new as far as we know (not checked beyond the references in `theory/theory.md`).
- **Caveat:** the estimator is attenuated, and the uncertainty in ρ was not propagated.

**H9 (real data, idea 1). In GFP proteins, equally functional backgrounds differ in robustness, and the wild type is more robust than its equally fit neighbours.**
- **M.** Gonzalez Somermeyer et al. 2022 (eLife), four GFP orthologues, about 1,100–1,200 single and 10,000–16,000 double mutants each. A noise null from wild-type barcodes, and a leave-one-out estimate of the neighbour's own effect. A model counterpart: 5 runs × 40 genotypes per condition (`experiments/realdata/analyze_gfp.py`, `sim_neighbour_test.py`).
- **A.** First part yes; second part no.
  1. ν differs by up to 0.156 between backgrounds (cgreGFP 0.742 against ppluGFP2 0.898, p = 3·10⁻²³).
  2. Among equally fit neighbours the excess is −0.020 to +0.013, with no consistent sign.
  3. In the model, the same statistic is |D| ≤ 0.0013 even where robustness is clearly selected (ν 0.991 against 0.957). So this statistic cannot detect idea 1. Idea 1's signature is ν above a matched null, which the GFP data lack.
- **Published:** Gonzalez Somermeyer et al. 2022 report local optimisation of robustness and threshold epistasis. **New:** the model showing that the neighbour statistic is not diagnostic.
- **Caveat:** fluorescence is not fitness. The GFP data contain no competitions.

**H10 (real data, P-D2). Harmful regulatory mutations combine antagonistically or additively.**
- **M.** Lagator et al. 2017 (eLife): λ PR promoter, 141 doubles, 6 replicates. Kemble et al. 2020 (Sci Adv): araA × araB promoters, 1,296 doubles, 5 environments. Two independent expert reviews (`analyze_lagator.py`, `analyze_kemble.py`).
- **A.** No within one element; consistent but untested between genes.
  1. λ PR without CI: 40 of 49 significant harmful pairs are synergistic. With each single used once: 16 against 3, p = 0.004. The model's Boolean output cannot represent graded expression.
  2. Kemble: 0 significantly synergistic harmful pairs in any arabinose environment. Mean antagonism over araB alleles: p = 0.018 (Env3), 0.13 (Env2).
  3. The revised hypothesis H-D2′ (no synergy between different genes) was made after the λ PR failure and is post hoc. The model itself predicts additivity between genes (Proposition 9), while Kemble's antagonism has a generic pathway explanation.
  4. Sign epistasis is about 7–28% of pairs in Kemble, against ≤ 0.2% in the model.
- **Published:** both datasets and their epistasis patterns (Lagator et al. 2017; Kemble et al. 2020). **New:** only the comparison with the model.
- **Caveat:** in Kemble only 3–5 harmful araB alleles; in Env2 the pattern rests mainly on one allele (A4C).

**H11. Doubles of two neutral mutations are rarely harmful (< 1%).**
- **M.** The model (exact enumeration), the GFP doubles with a noise null, and λ PR with CI.
- **A.** Partly.
  1. Model: 0.08–0.30% (evolved) and 0.44–0.84% (null) at b 6 and 10; 1.4% at b 4, so it depends on parameters.
  2. GFP: 0.3–0.7% (amacGFP, ppluGFP2), 1.6% (cgreGFP), 1–2% (avGFP).
  3. λ PR with CI: 6 of 22 neutral doubles are harmful, against the bound.
- **Published / New:** the GFP and λ PR numbers come from the published data; the comparison is ours.
- **Caveat:** "neutral" thresholds differ between the model (exactly neutral) and the data (within 1.2-fold or 0.1 log10).

**H12 (real data, Prop. 9). Harmful mutations in different genes combine additively on log fitness; complete losses in a shared module mask each other.**
- **M.** Costanzo et al. 2016 yeast SGA data: single and double mutant fitness for millions of gene pairs. Harmful: single-mutant fitness < 0.8. Baseline: neutral × neutral pairs. Primary set: deletion × deletion (NxN). Two fitness scales. Bootstrap over genes or complexes. One independent review (`experiments/realdata/analyze_costanzo.py`, `results/realdata/analysis_costanzo.txt`).
- **A.** Partly; the test is limited by noise and by the choice of scale.
  1. Between modules, harmful pairs are centred on zero epistasis on the log scale (median ε −0.003, neutral pairs −0.002).
  2. Significant interactions have the same sign balance as in neutral pairs (61% vs 60% negative). About 10% of harmful pairs are called synergistic, so "no synergy" is not supported on this scale.
  3. Two measurements of the same pair correlate at only 0.42. Noise alone would put about 9% of measurements beyond ±0.08, so the fraction of truly additive pairs cannot be estimated.
  4. On an additive growth-rate scale the same pairs are mostly antagonistic (63%).
  5. Complete losses in one non-essential complex mask each other: 26% positive vs 6% negative. This is the model's collapse case.
  6. Partial losses (temperature-sensitive alleles) in essential complexes are synergistic: 68% negative. This is graded loss, outside the Boolean model.
- **Published:** the data and the complex-level patterns (Costanzo et al. 2016; Baryshnikova et al. 2010, from memory, not checked). **New:** the comparison with Prop. 9 and the neutral-pair baseline.
- **Caveat:** gene deletions, not regulatory mutations; colony size is not exactly either fitness scale.

**H13 (real data, idea 1, P9). Native regulatory sequences are more robust to single mutations than random sequences of matched expression.**
- **M.** Vaishnav et al. 2022 measured test library (GEO GSE163045). 160 native 80-bp promoter fragments with 2,832 single mutants, against 1,072 random sequences with 3,324 mutants. Matched on the parent's expression; GC-adjusted regression; cluster bootstrap. Positive control: the authors' designed robust and fragile sequences. One independent review (`experiments/realdata/analyze_vaishnav.py`, `results/realdata/analysis_vaishnav.txt`).
- **A.** No.
  1. The assay detects robustness: designed robust minus fragile is −0.124 [−0.153, −0.095] in the fraction of mutants that change expression by ≥ 1 unit.
  2. Natives are not more robust. Matched on expression, their non-robust fraction is higher by +0.033 [+0.007, +0.058]. After adjusting for their AT-richness, the difference is −0.001 [−0.034, +0.026].
  3. A native advantage larger than about 0.03 (20% of the non-robust fraction) is excluded.
  4. Robustness varies among parents to a similar degree in natives and random sequences once each parent's measurement shift is removed (χ²/df 1.4–1.5 vs 1.3–1.4).
- **Published:** Vaishnav et al. report model-predicted robustness by gene class and validate designed robust and fragile sequences. **New as far as we know (not checked):** the measured native-vs-random comparison.
- **Caveat:**
  - Fragments are measured outside their native promoter.
  - Theory predicts selected robustness mainly at large N·u; one yeast promoter is probably at N·u ≤ 1 (estimate, not checked).
  - So this is weak evidence against P9, not a refutation.

## 4. Main message (one paragraph)
In a Wagner-type GRN model, genotypes of equal fitness are not equivalent. When populations carry mutants, they concentrate on robust genotypes. The size of this effect is predicted without free parameters at large N but not at small N. Having fewer harmful neighbours matters at first order in the mutation rate; having milder ones matters only at second order. Having more routes upward is selected against, because survivors are the genotypes that have not found an exit. Fitness transmission along lines of descent (the spine formula) predicts long-term contributions and the winners of competitions between equally fit clones. Real data show that equally functional proteins differ in robustness. They do not yet test idea 1 directly, because no matched null or competition exists. The model's prediction about epistasis between regulatory mutations fails within one promoter. Between genes it is only consistent with the data, after the fact. In yeast double deletions, harmful pairs in different modules are centred on additivity in log fitness, but measurement noise and the choice of fitness scale prevent a sharper test. Native promoter fragments are not more robust than random sequences of matched expression. The 2024 paper's Fig. 6 shows lower mutational load with a network, not faster adaptation.

## 5. Open problems and proposed solutions

| Problem | Proposed solution | Status (tested / not tested / cost) |
|---|---|---|
| The tU clock (Proposition 3.2) is untested | Equilibrium runs started from random optimal genotypes | not tested; rough estimate ~1 day of compute |
| Δν disagreement at N 50, NU 1 (0.011 against 0.027) | Rerun both protocols with the same starts and lengths | not tested; hours |
| No finite-N theory for Δν (H4 fails at N 50) | Add drift load to the Fleming–Viot computation | no solution yet |
| P5: competitions between optimal networks matched on ν | Competitions of networks differing in harmful mutation count vs mildness | not tested |
| P7: depletion of upward routes right after a shift | Apply target shifts to equilibrated populations | not tested |
| P-E1: synergy only at p > 1 | Grid runs with `-p 2` | not tested |
| Fragility slope test inconclusive (H8) | More cohorts; report OLS and IV with the k = 2 calibration; propagate the uncertainty in ρ | not tested |
| Boolean output cannot represent graded expression (H10) | Add a graded (sigmoid) output mode to evonet | no solution yet (design needed) |
| Prop. 9 test limited by noise and fitness scale (H12) | Use pairs measured in several independent screens; fit the fitness scale from triple mutants (Kuzmin et al. 2018, from memory, not checked) | not tested |
| Sign epistasis rate in the model (≤ 0.2%) vs data (7–28%) | Compare with the near-complete DHFR landscape (Papkou et al. 2023) | data downloaded (`results/realdata/papkou/`); not analysed |
| P9 test used fragments out of context (H13) | Compare natives of genes under stabilizing selection with the other natives; or measure full-length promoters | not tested; data local |
| 2024 paper: speed difference not fully separated | Fix the archived mutation bugs one at a time in v2 | not tested |
| Row-swapping recombination of Wagner's model not available | Implement it correctly in v2 | not tested |

## 6. Suggested next questions
1. **Done (H12): are harmful mutations in different genes additive in yeast (Prop. 9)?** On the log scale, centred on additivity; the test is limited by noise and by the fitness scale.
2. **How common is sign epistasis on a near-complete real landscape?** Papkou 2023 DHFR (261,333 genotypes) gives the rate and how many neighbours share a genotype's fitness. These set real-data benchmarks for H2 and H10. Cost: a day.
3. **Done (H13): are native regulatory sequences more robust than random sequences of matched function?** Not in 80-bp fragments. Next: natives of genes under stabilizing selection against the rest, in the same data. Cost: a day.
4. **Does selection for robustness follow the tU clock?** This tests Proposition 3.2. Cost: simulations.
5. **Do robust genotypes win long competitions under mutagenesis in real organisms?** Result 2e predicts it. Existing virus experiments ran only 4–8 generations (Sanjuán et al. 2007). This would need a new experiment or a collaboration.

## 7. Toward a practical solution
For a modeller who uses a GRN or another genotype–phenotype map:
1. Compare a population's neighbourhood with a neutral-walk null of equal fitness, not with random genotypes — rests on H3, H4.
2. Report the mutational load separately from the adaptation speed when comparing maps — rests on H1 (Fig. 6).
3. Rank equally fit genotypes first by the number of harmful mutations, then by their mildness — rests on H5, H7.
4. Use the spine formula, at the genotype level, to predict long-term contributions; class-level versions over-predict unfit classes — rests on H7.
5. Do not use "wild type against neutral neighbours" as a test of robustness selection — rests on H9.
6. Do not use a Boolean output to predict epistasis within one regulatory element — rests on H10.
7. When testing epistasis predictions on double-mutant data, compare harmful pairs with a neutral-pair baseline and report both fitness scales — rests on H12.

**What is still missing:**
- a finite-N theory of robustness;
- a graded-expression version of the model;
- a real-data test with a matched null;
- competitions long enough to separate count from mildness.

## 8. Intuition: where this ends (opinion)
1. The project will probably end with a theory paper. It would show that selection on equal-fitness genotypes is real but small (Δν of a few percent), set by the number of harmful neighbours, and predictable at large N.
2. The main practical outcome is likely the spine formula and the neutral-walk null as standard tools, more than a new biological claim.
3. The results should hold for large populations with many mutations per generation, such as microbes and viruses. They should be weak or absent in small populations and at low mutation rates.
4. The key unknown is whether any real dataset can show selection for robustness against a matched null. Without that, idea 1 remains a model result.

**Uncertainty:** graded expression, synergy at p > 1, or real sign epistasis (7–28%) could change the GRN map's behaviour enough to alter these conclusions.

## 9. Key references
- Papadadonakis, Kioukis, Karageorgiou & Pavlidis 2024. PeerJ 12:e17918. doi:10.7717/peerj.17918 — the 2024 paper rerun in H1.
- van Nimwegen, Crutchfield & Huynen 1999. PNAS. doi:10.1073/pnas.96.17.9716 — neutral networks; order-1 term of H4.
- Wilke et al. 2001. Nature. doi:10.1038/35085569 — survival of the flattest; background of H5.
- Sella & Hirsh 2005. PNAS. doi:10.1073/pnas.0501865102 — weak-mutation stationary distribution; H3.
- Azevedo et al. 2006. Nature. doi:10.1038/nature04488 — recombination selects robustness in a Wagner model; H4.
- Ciliberti, Martin & Wagner 2007. PNAS. doi:10.1073/pnas.0705396104 — robustness of GRN maps; H2.
- Frank 2012. J Evol Biol. doi:10.1111/j.1420-9101.2012.02498.x — Price equation with transmission; H7.
- Smerlak 2021. J Theor Biol. doi:10.1016/j.jtbi.2021.110699 — evolution maximises reproductive value; H4, H6.
- Sanjuán et al. 2007. PLoS Genet. doi:10.1371/journal.pgen.0030093 — robustness competitions in VSV; question 5.
- Lagator et al. 2017. eLife. doi:10.7554/eLife.25192 — λ PR double mutants; H10.
- Kemble et al. 2020. Sci Adv. doi:10.1126/sciadv.abb2236 — araA × araB promoter pairs; H10.
- Gonzalez Somermeyer et al. 2022. eLife. doi:10.7554/eLife.75842 — GFP orthologue landscapes; H9, H11.
- Costanzo et al. 2016. Science. doi:10.1126/science.aaf1420 — yeast genetic interactions; H12.
- Papkou et al. 2023. Science. doi:10.1126/science.adh3860 — DHFR landscape; question 2.
- Vaishnav et al. 2022. Nature. doi:10.1038/s41586-022-04506-6 — measured promoter test library; H13.
