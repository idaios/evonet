# Theory for evonet: neighbourhoods, transmission of fitness, and the genotype–phenotype map

Working notes for the second paper, revised in December 2026 after two independent reviews (theory;
simulation and statistics) and three mathematical notes:

* `math/idea1_neighbourhoods.md` (idea 1; proofs of Theorems 1–5, Propositions 3.1–7);
* `math/idea2_transmission.md` (idea 2; the spine formula, Theorems 1–7);
* `math/network_dynamics.md` (the genotype–phenotype map, the DFE, epistasis, recombination load).

This file states the results, what has been checked, and what has not. Proofs are in the notes.
Status labels:

* **[derived]**: derivation in this file or a note, under the stated assumptions;
* **[checked]**: also verified numerically (script or experiment named);
* **[partly checked]**: some predictions hold, others fail or are untested (stated);
* **[conjecture]**: argument only.

Corrections made in this revision are marked *(revised)*.

## 0. Setting and notation

* Haploid Wright–Fisher population of constant size $N$. Genotype $g \in \{0,1\}^L$; in evonet
  $L = 2nb$ ($n$ genes, two regions of $b$ bits each).
* Development $g \mapsto$ attractor $\mapsto$ fitness $w(g) = \exp(-d^p/s)$, where $d$ is the number of
  key genes whose state differs from the target.
* Mutation *(revised)*: each offspring receives $\text{Poisson}(U)$ flips (in evonet $U = \mu$, `population.c`).
  A single flip moves $g \to g'$ with probability $K(g,g')$. Each bit has a fixed flip probability,
  independent of its value, so $K$ is symmetric; the sites are *unequally* weighted (control bits have weight
  $p_\text{ctrl}$). The per-generation kernel is $M = e^{U(K-I)}$, not $(1-U)I + UK$. The two agree only to first
  order in $U$, which matters for Result 1b.
* Neighbourhood quantities (measured by `-neigh`):
  * neutrality $\nu(g) = \sum_{g'} K(g,g')\,\mathbf 1[w(g') = w(g)]$;
  * neighbourhood quality $q(g) = \sum_{g'} K(g,g')\,w(g')$, the expected fitness of a random single
    mutant (`neigh_mean_fitness`). A neighbourhood can be better than another without containing fitter
    genotypes (the definition of idea 1).

## 1. The genotype–phenotype map

**Result 0 [derived, heuristic; checked for $n = 10$].** For random networks, the probability that a random
binding-bit mutation changes fitness falls roughly as $c/(b-1)$.

*Argument.* $W_{ij} = \pm$ popcount of shared binding bits, so the input sum of gene $i$ has a standard deviation
of order $\sqrt n\,(b-1)/4$, while one flip changes it by $O(1)$. The phenotype changes only if an input sum crosses
0, with probability $O(1/(b-1))$. `math/network_dynamics.md` (Theorem 7, attractor margins) gives the mechanism.

*Check.* evonet, $n = 10$, 400 random genotypes per $b$, `-generations 0 -neigh 400 -p_ctrl 0`:

| $b$ | 3 | 4 | 6 | 8 | 11 | 16 | 21 | 31 |
|---|---|---|---|---|---|---|---|---|
| P(fitness changes) | .104 | .086 | .058 | .045 | .034 | .019 | .014 | .014 |
| × $(b-1)$ | .21 | .26 | .29 | .31 | .34 | .29 | .29 | .41 |

*(revised)* $c$ is not constant (0.21 to 0.41); about 0.28 over the middle of the range. Its dependence on $n$ has
not been tested (only $n = 10$).

**The map in numbers** (`math/network_dynamics.md`, an independent re-implementation that agrees with `grn.c` on
60,000 genotypes):

* Random genotypes on the optimum plateau: 95.7% of mutations neutral (`null_neutral` 0.956–0.958 in every grid
  condition). Evolved optimal genotypes: 99.2–99.4%.
* At evolved optima most deleterious mutations are control-bit flips that close or reopen a gene: a floor of about
  $p_\text{ctrl}/2$ per mutation that evolution cannot buffer. So "98% neutral by construction" holds for binding
  bits only.
* The distribution of fitness effects is bimodal: loss of one gene ($\Delta d = 1$), or collapse of the network to
  silence (large $\Delta d$).
* Epistasis between deleterious mutations is antagonistic or additive in 97–98% of pairs at $p = 1$ *(revised Dec 2026:
  1000 genotypes per set, `paper2/figures/fig2.py`; the earlier 40-genotype estimate was noisy)*. Synergy at $p = 1$ is
  rare (2.0–3.4% of harmful pairs, upper 95% limit 5.1%), not absent; strong synergy needs $p > 1$ (prediction P-E1).
* The mutational load is predicted without free parameters: equilibrium mean fitness 0.9843 predicted against 0.9841
  observed (Haldane–Muller with the measured deleterious rate).

**Consequence for EvoNET 2024, Fig. 6** *(revised: now a reanalysis, `experiments/paper2024/FINDINGS.md`).* The
published figure compares the network model under $\exp(-\sqrt d/5)$ with a direct model under $\exp(-d^2/5)$.
Rerun with one fitness function for both, the network model is still slower to reach mean fitness 0.95 at
$\mu = 0.05$ (2,493 against 128 generations). Without a network every mutation at the optimum is deleterious, so
mean fitness settles near $e^{-\mu}$ and 0.95 is reached only by a fluctuation above it. That is why the direct model's time
explodes at high $\mu$, earlier at larger $N$ where fluctuations are smaller ($\mu = 0.08$ at $N = 500$, 0.07 at $N = 2000$). Past 0.95 the network model holds mean fitness at 0.9994–0.9996 for every $\mu$ from 0.05 to 0.10. With an endpoint that the load does not affect (more than half the population optimal), the
direct model reaches the optimum first at every $\mu$ (84–112 against 1,518–2,493 generations). The figure shows
a lower load, not faster adaptation. *(review, Dec 2026)* Part of the lower load is genome size, since $\mu$ is per genome
(600 sites against 10). At the same rate per site ($\mu/60$) the direct model's load is 0.0009–0.0017 against the
network's 0.0004–0.0006. The share of harmful mutations is 1.67% (direct, per site), 1.14–1.22% (network genotype at random
on its optimum plateau, neutral-walk null) and 0.52–0.63% (evolved network): about 1.4-fold from network structure and
about 2-fold from selection (`experiments/paper2024/FINDINGS.md`).

## 2. Idea 1: where populations sit on a plateau of equal fitness

Let $S$ be a set of genotypes of equal fitness $w_0$ and $R$ the lower-fitness genotypes reachable from it.

### 2.1 Weak mutation ($NU \to 0$): no neighbourhood preference

**Result 1a [derived; exact for Moran, `math/idea1_neighbourhoods.md` Theorem 1].** Under weak mutation the
stationary distribution depends on a genotype only through its fitness; it is uniform on each connected neutral set.

*Derivation.* Substitution rates $r(g \to g') = NUK(g,g')\pi_\text{fix}(g \to g')$; with $K$ symmetric and
$\pi_\text{fix}(g\to g')/\pi_\text{fix}(g'\to g) = \Phi(w(g'))/\Phi(w(g))$, detailed balance gives a stationary
distribution $\propto \Phi(w(g))$ (Sella & Hirsh 2005).

The leading correction is first order in $NU$ (Proposition 3.1, robustness tilt): $\Delta\nu \approx
2N\,\mathrm{Var}(\nu)\,U \approx 0.01\,NU$ on evonet's optimum. Placement is a function of $tU$, not $t$
(Proposition 3.2): the neutral walk on the optimum plateau has a correlation time of 750–1,350 proposals.

*Remark.* `-null_walk` samples the uniform distribution on the connected neutral set (10,000 proposals are enough:
1,000 are not, 10,000 and 100,000 agree; simulation review). So **population − null** measures the departure from
the weak-mutation regime.

### 2.2 Infinite population: the effective neighbourhood

In the infinite-population limit, genotype frequencies follow $x_{t+1} \propto MWx_t$ and the equilibrium is the
Perron vector of $MW$.

**Result 1b [derived; checked, revised].** Restricted to $S$, and assuming every $h \in R$ has $w_h < w_0$ with
$U \ll w_0 - w_h$, the equilibrium is to second order in $U$ the Perron vector of

$$
A(U) \;=\; K_{SS} \;+\; U\,K_{SR}\,\big(\Phi + \tfrac12 I\big)\,K_{RS},\qquad
\Phi = \text{diag}\!\left(\frac{w_h}{w_0 - w_h}\right)_{h\in R}.
$$

*(revised)* The earlier version had $\Phi$ without the $+\tfrac12$: that is correct only for the kernel
$(1-U)I + UK$. With Poisson mutation, as in evonet, $M = e^{U(K-I)}$ adds $\tfrac{U^2}{2}K_{SR}K_{RS}$ to the
$S$–$S$ block: two flips in one generation that leave $S$ and return, whatever the fitness of the intermediate.
With the old $A(U)$ the error is $O(U)$, not $O(U^2)$. With $\Phi + \tfrac12$, halving $U$ divides the error by
2.96, 3.40, 3.65, 3.81 → 4 (exact Poisson kernel, theory review). `check_neutral_eigen.py` passed only because it used
the simplified kernel. The derivation also needs a spectral gap in $K_{SS}$ that the test landscape lacks.
`math/idea1_neighbourhoods.md` Theorem 3 gives the exact effective kernel and Corollary 3.2 the Poisson form.

*Interpretation.*

* **Order 1:** only neutral connectivity matters (van Nimwegen et al. 1999). The population sits where the neutral set
  is most connected, so it is more robust than the set's average.
* **Order $U$:** a genotype also gains weight through deleterious neighbours, counted by $\phi(h) + \tfrac12$. Milder
  neighbours count more. *(revised)* "Grows without bound as $w_h \to w_0$" lies outside the expansion: nearly neutral
  neighbours behave as members of $S$.
* *(revised)* In the numerical check, the excess of $q$ in the population over the uniform null (0.796 against 0.767 at
  $U = 0.05$) is entirely the order-1 neutrality effect. The Perron vector of $K_{SS}$ alone gives 0.800. The order-$U$
  term slightly lowers mean $q$. The mild-neighbour term has to be tested among genotypes of equal neutrality.

*Relation to reproductive value.* With $K$ symmetric the left Perron vector of $MW$ is $Wx$. On a neutral set the
equilibrium distribution and the reproductive value coincide. Smerlak (2021) showed that quasispecies move toward peaks
of reproductive value, not of fitness or flatness. Result 1b is a perturbative form of that statement for neutral sets.

**Which property matters, and how much** (`math/idea1_neighbourhoods.md` Theorem 4). Two places of equal fitness grow
at long-run rates that differ by

* $\sigma \approx U\,\Delta\nu$, first order in $U$, if one has *fewer* deleterious neighbours (robustness);
* $\sigma \approx U^2\,\Delta c/L$, second order, if both have equally many but one has *milder* ones.

In evonet, equally fit genotypes differ mainly in the **number** of deleterious neighbours (`math/network_dynamics.md`).
Severity differences come from the share of collapse mutations.

**Parameter-free prediction for evonet** (Corollary 3.4; Fleming–Viot computation on the optimum plateau). At
equilibrium, a clonal population at $NU \gtrsim 10$ has `neigh_neutral` → 0.992, `neigh_mean_fitness` → 0.998 and
mean fitness $e^{-0.008U}$. Grid, $N = 1000$, $\mu = 0.5$: mean fitness 0.99577 against 0.99601 predicted.

### 2.3 Equilibrium experiment *(new; `experiments/idea1_equilibrium.py`, `experiments/analyze_idea1eq.py`)*

The grid (2.5) mixed populations still adapting with populations at the optimum. Here every run starts from one evolved
optimal genotype (`neigh_neutral` 0.9945) and evolves for $5000/\mu$ generations, i.e. 5,000 mutations per lineage,
several times the correlation time. $n = 10$, $b = 10$, target 1100110011, $s = 5$, $p = 1$; 10 runs per condition;
statistics averaged over the second half of each run; mean (SE) over runs. $\Delta\nu$ = `neigh_neutral − null_neutral`;
`null_neutral` is 0.955–0.957 in every condition.

| $N$ | $NU$ | $\Delta\nu$, clonal | $\Delta\nu$, crossover 0.5 | `neigh_neutral`, clonal | mean fitness, clonal (predicted) |
|---|---|---|---|---|---|
| 50 | 0.1 | 0.012 (0.004) | 0.017 (0.006) | 0.968 | 0.99981 (0.99998) |
| 50 | 1 | 0.011 (0.006) | 0.017 (0.003) | 0.967 | 0.99905 (0.99984) |
| 50 | 10 | 0.024 (0.003) | 0.032 (0.001) | 0.980 | 0.99606 (0.99840) |
| 500 | 10 | 0.027 (0.003) | 0.038 (0.001) | 0.983 | 0.99963 (0.99984) |
| 50 | 100 | 0.027 (0.002) | 0.032 (0.001) | 0.983 | 0.97889 (0.98413) |
| 500 | 100 | 0.035 (0.001) | 0.037 (0.001) | 0.990 | 0.99822 (0.99840) |

* **The parameter-free prediction holds at $N = 500$, $NU = 100$** (0.990 neutral against 0.992; mean fitness 0.99822
  against 0.99840), **and fails at $N = 50$**: populations are less robust and less fit (0.97889 against 0.98413 at
  $NU = 100$). The infinite-population theory leaves out drift load in small populations.
* **$\Delta\nu$ does not depend on $N$ and $U$ only through $NU$** (P3 of the note falsified). At equal $NU$, $N = 500$
  is more robust than $N = 50$: clonal $NU = 100$, difference −0.007, $t = -2.9$; crossover $NU = 10$, −0.006,
  $t = -3.8$; crossover $NU = 100$, −0.005, $t = -5.7$; clonal $NU = 10$, −0.003, $t = -0.7$ (Welch, 10 runs each).
* **Recombination raises robustness** at every $NU \ge 10$, by 0.002–0.011. `math/network_dynamics.md` §3.6–3.7
  explains it through selection on sign structure (recombination load purges repressors).
* At $NU \le 1$ the gain is 0.011–0.017 with large errors, above the first-order prediction ($\approx 0.001$–0.01).
  Inconclusive.
* The runs began near the equilibrium value, so the $tU$ clock (Proposition 3.2) is not tested here. That needs runs
  started from random optimal genotypes.
* *Disagreement to resolve:* the note reports $\Delta\nu = 0.027 \pm 0.005$ at $N = 50$, $NU = 1$, against
  $0.011 \pm 0.006$ here. Different starting genotypes and run lengths are the likely cause.

### 2.4 While adapting: survivors have fewer routes upward

**Result 1c [derived in the weak-mutation (SSWM) regime; algebra checked].** Let $b(g)$ be the mutation-weighted number
of beneficial neighbours of $g \in S$ and $\kappa = N\pi_\text{fix}(s)$. Conditioned on not having left $S$, a
monomorphic population converges to the quasi-stationary distribution $\nu$, the Perron vector of
$Q = A_S - \kappa U\,\text{diag}(b)$, with

$$
E_\nu[b] \;=\; \frac{-\lambda_\text{max}(Q)}{\kappa U} \;\le\; \bar b_S,
$$

with equality only if $b$ is constant on $S$ (proof: $Q$ symmetric, $\mathbf 1^\top A_S = 0$, Rayleigh principle).
*(revised)* With evonet's unequal site weights, rates are $U\,K(g,g')$, not $U/L$. Theorem 5 of the note adds that the
survivors' mean $b$ falls **monotonically** with time on the plateau, and that the leaving time has a decreasing hazard.

*(revised) Scope.* The derivation is for strong selection and weak mutation. Its use at $N\mu$ up to 50 in the grid is an
extrapolation. `check_qsd.py` simulates the same Markov chain, so it checks the algebra and the convergence, not population
genetics. Its robust output is a 15–20-fold depletion of exits among survivors relative to the uniform null. The survivors'
absolute mean $b$ rests on 1–4 individuals. The factor $E_\nu[b]/\bar b_S$ compares initial escape rates. The mean escape
time from a uniform start is $\mathbf 1^\top(-Q)^{-1}\mathbf 1/|S|$.

**After an environmental shift** (Proposition 7 of the note). A genotype's new upward routes are a subset of its old
deleterious mutations: $b_\text{new}(g) \le 1 - \nu_\text{old}(g)$. Populations made robust before a shift therefore start
with fewer routes than random equal-fitness genotypes (on evonet's map 0.0012–0.0015 against 0.0021–0.0034). This needs no
conditioning, so it acts at the moment of the shift. Conditioning (Result 1c) adds to it later.

*Consequence for idea 1.* "Better neighbourhood" in the sense of more robust is selected when the population carries
mutants. In the sense of more routes upward it is selected *against*, for two reasons: survivors are the ones that have not
found an exit, and robustness removes future routes.

### 2.5 Grid results (`experiments/run_grid.py`, 36 conditions × 20 runs)

$n = 10$, $b = 10$, $s = 5$, $p = 1$, 5,000 generations, burn-in 1,000, null walk 10,000 proposals.

* **Constant environment, no recombination.** Population − null in mean mutant fitness: +0.0001 (−0.008, +0.008) at
  $N\mu = 0.5$; +0.005 / +0.006 at $N\mu = 5$ (CIs touch 0); +0.014 to +0.015 at $N\mu \ge 50$.
  *(revised)* This is **consistent with** Results 1a and 1b, not a confirmation. The low-$N\mu$ clonal populations were not at
  the optimum: mean fitness 0.749 (N 100, μ 0.005), 0.945 (N 100, μ 0.05), 0.972 (N 1000, μ 0.005); at $N\mu = 0.5$ only 3 of
  20 runs reached it. Their suboptimal samples are in the regime of Result 1c (`neigh_better` − null = −0.0025). At $N\mu =
  0.5$ a lineage makes about 20 neutral substitutions in 4,000 generations, too few to mix. The equilibrium experiment (2.3)
  replaces this comparison.
* **Constant environment, recombination ($r = 0.5$).** +0.010 to +0.017 in all six $N\mu$ conditions, almost all from fewer
  deleterious neighbours. *(revised)* This contrast compared optimal (recombining) with mostly suboptimal (clonal) populations.
  The equilibrium experiment confirms a smaller recombination effect at matched fitness (2.3). Mechanism: selection on sign
  structure through recombination load, not Kondrashov-type purging, since synergy is rare at $p = 1$ (2–3% of harmful pairs, Section 1).
  Azevedo et al. (2006) found that recombination selects for robustness in a Wagner-type model.
* **Shifting environment** (2 of the 10 target genes flipped every 250 generations) *(revised: all conditions and multiplicity
  control; `experiments/analyze_phase.R`, Benjamini–Hochberg over 180 condition × phase intervals, 144 significant at q < 0.05).*
  * Population − null in $P(\text{better})$ splits by $N\mu$, not by $\mu$. For $N\mu \le 5$ it is significantly negative in
    every condition (pooled over phases, q ≤ 3.4e-4, Benjamini–Hochberg over the 18 conditions), as Result 1c predicts.
  * At $N\mu = 50$ it is mixed: positive at $N = 100$, $\mu = 0.5$ (+0.008 clonal, +0.002 crossover), slightly negative at
    $N = 1000$, $\mu = 0.05$ (q ≈ 0.04–0.05; several phases not significant, crossover at phase 226 about zero, +0.0001, q 0.64).
  * At $N\mu = 500$ it is about zero, or positive without recombination (+0.002). At $N = 1000$, $\mu = 0.5$ with crossover or
    free recombination, phases 1 and 26 are significantly negative (phase 1: −0.0026 crossover, −0.0025 free; phase 26: −0.0008 and −0.0016).
  * Double mutants and staged routes (neutral first step, fitter double mutant) are depleted in the same conditions as single
    mutants. Two steps do not rescue the "more routes upward" sense of idea 1.
  * One generation after a shift, clonal, $N = 1000$, $\mu = 0.05$: single mutants +0.005 [+0.000, +0.009]. The depletion is
    built within 25 generations after the shift. Proposition 7 predicts a deficit already at the shift when $N\mu$ is large;
    this condition ($N\mu = 50$, not equilibrated before the shift) does not test it.
  * Positive values at high $N\mu$ fit back-mutation of individuals carrying a recent deleterious mutation (size-biasing,
    Proposition 6 of the note). *To check:* condition on individuals at the modal fitness.

### 2.6 Two equally fit places with only deleterious neighbours

Places A and B have the same fitness, no fitter neighbours, and deleterious neighbours that are mild around A ($1 - s_A$)
and severe around B ($1 - s_B$).

**Result 1d [partly checked, revised].**

1. *Weak mutation:* no preference (Result 1a).
2. *Mutant clouds, no recombination:* each place grows at $\lambda \approx 1 - U + \frac{U^2}{L}\frac{1-s}{s}$ (needs
   $U \ll s_A$; 17% off at $U = 0.1$). The places compete with $\sigma \approx \frac{U^2}{L}\big[\frac{1-s_A}{s_A} -
   \frac{1-s_B}{s_B}\big]$, second order in $U$.
3. *(revised)* Two effects were missing from the predictions:
   * **Head start.** Each place started as pure peak genotypes, which carry more reproductive value than the equilibrium
     cloud, and A gains more. In log-odds the head start is 0.16 ($U = 0.01$, $r = 0$), 0.74 ($U = 0.1$, $r = 0$),
     0.08–0.17 ($r = 0.5$).
   * **Variance cost at finite $N$** (Proposition 4.3 of the note; Gillespie). A's clouds vary more in reproductive value,
     which costs $(m_{2,A} - m_{2,B})/N$ per generation. At $N = 100$, $U = 0.01$ this cancels the head start: predicted
     0.502, observed 0.496 ± 0.022 (2,000 replicates), and the mean frequency of A rises to 0.531 by generation 50 and then
     falls.
4. *With recombination* in the toy model, the preference is stronger. *(revised)* The toy recombines only within a place;
   evonet recombines across the whole population and would form A × B hybrids. The earlier explanation (mild single mutants
   imply synergistic epistasis, which recombination purges) does not apply to evonet at $p = 1$, where epistasis is
   antagonistic or additive (Section 1).

*Check* (`theory/toy_twoplace.c`, `theory/check_twoplace.py`). $L = 20$, $s_A = 0.05$, $s_B = 0.5$, double and higher mutants
at fitness 0.05. "Predicted" includes the head start (theory review); more replicates where the review reran them.

| $N$ | $U$ | $r$ | predicted, old | predicted, with head start | simulated (SE) |
|---|---|---|---|---|---|
| 100 | 0.01 | 0 | 0.50 | 0.502 (with variance cost) | 0.496 (0.022) |
| 300 | 0.01 | 0 | 0.51 | 0.54–0.56 | 0.50 (0.023) |
| 100 | 0.1 | 0 | 0.68 | 0.82 | 0.667 (0.021) |
| 300 | 0.1 | 0 | 0.91 | 0.97 | 0.828 (0.012) |
| 300 | 0.01 | 0.5 | 0.62 | 0.64 | 0.597 (0.021) |
| 1000 | 0.01 | 0.5 | 0.84 | 0.85 | 0.82 (0.02) |
| 100 | 0.1 | 0.5 | 0.94 | 0.95 | 0.92 (0.013) |

Without recombination the simulations fall short of even the corrected large-$N$ predictions. The variance cost accounts for
the shortfall at $N = 100$, $U = 0.01$; at $U = 0.1$ it is not yet computed.

*Answer to the question (revised).* The population ends up at the place with milder neighbours only if it carries mutants,
$N s_A$ is large, and (in the toy) mating is within places. The preference is second order in $U$, and at small $N$ the
variance cost can cancel or reverse it. Fewer deleterious neighbours (first order) matter much more than milder ones.

### 2.7 Predictions for idea 1

From `math/idea1_neighbourhoods.md` §4 (P1–P9) and `math/network_dynamics.md` §4, with their status:

* **P1** (parameter-free equilibrium values, 2.2): holds at $N = 500$; fails at $N = 50$ (2.3).
* **P2** ($tU$ clock): untested (2.3).
* **P3** ($\Delta\nu$ depends on $NU$ only): falsified; $N$ matters at equal $NU$ (2.3).
* **P4** (survivor conditioning): plateau residence lowers `neigh_better`; time to the next fitness step has a coefficient
  of variation > 1. Consistent with the shifting-environment grid at $N\mu \le 5$; the hazard prediction is untested.
* **P5** (two places): fewer deleterious neighbours first order, milder ones second order. Competitions between optimal
  networks matched on $\nu$ are needed.
* **P7** (after a shift): `neigh_better` ≈ 0.0014 against `null_better` ≈ 0.0045 one generation after a 2-gene shift, for
  populations equilibrated at $N = 1000$, $\mu = 0.5$. Untested; needs shifts applied to the equilibrium populations.
* **P-N1** (`null_neutral` → 0.957): confirmed in every grid condition.
* **P-E1** (synergistic epistasis and a recombination advantage only at $p > 1$): untested.
* **P9 / real data** (natural regulatory sequences have fewer harmful mutations than random sequences of matched function,
  concentrated in large-effect mutations; the gap grows with $N_e\mu$): Section 4.

## 3. Idea 2: fitness is an inherited trait, and its transmission is limited

### 3.1 One generation

**Result 2a [derived; revised].** With parents drawn in proportion to fitness, the expected change in mean fitness is

$$
\Delta\bar w = \beta\,\frac{V_w}{\bar w} \;-\; \ell ,
$$

where $\beta$ is the regression slope of offspring fitness on (mid-)parent fitness over the selected parents and $\ell$ the
transmission loss (Price equation written as Fisher's theorem plus a transmission term; Frank 2012).
*(revised)* The pooled slope `po_slope` is not $(1-r)\beta_c + r\beta_r$. Mid-parent values have half the variance under
random mating, so the pooled slope is $[(1-r)\beta_c + r\beta_r/2]/(1 - r/2)$. The identity holds with the pooled $\beta$ and
the code's `trans_loss`. Predictions that need $\beta_c$ and $\beta_r$ use `po_slope_clonal` and `po_slope_recombinant`.

### 3.2 Many generations: the spine formula

**Result 2b′ [derived, exact in a large population; `math/idea2_transmission.md` Theorem 2].** The expected number of
descendants that an individual leaves $k$ generations later is

$$
c_k \;=\; E\Big[\prod_{t=0}^{k-1} \frac{w(G_t)}{\bar w_t}\Big],
$$

the expected product of relative fitnesses along one random line of descent (the spine), mutated and recombined with fit
mates as evonet builds offspring. It gives the individual's fitness at $k = 1$, one-generation transmission at $k = 2$
(slope exactly 1 on the one-step prediction), the mutational load at intermediate $k$, and the reproductive value as
$k \to \infty$. The earlier Results 2b (linear), 2c (fitness classes) and 2d (fragility) are approximations to it.

**Result 2b [derived; linear approximation].** To first order in $\delta = w/\bar w - 1$,
$c_k(\delta) = 1 + \delta\,(1-\beta_*^k)/(1-\beta_*)$ with $\beta_* = (1-r)\beta_c + r\beta_r/2$. Recombination lowers
transmission twice: co-adapted combinations break ($\beta_r < \beta_c$), and a recombinant carries half of the genome.
*(revised)* It fails beyond a few generations because fitness at mutation–selection balance is strongly skewed: the dropped
term contributes $\propto E[\delta^3]/\mathrm{Var}(\delta)$, which is negative. In the grid,
cor(predicted, observed `lineage_slope`) = −0.047 over 225 runs (median observed/predicted 0.27). The single-seed table of the
earlier version is dropped. Its predicted values averaged $A_K(\beta)$ over lines, which inflates long lags (Jensen).

**Result 2c [derived; partly checked, revised].** With fitness classes and a Markov assumption, $c_k = (DT)^k\mathbf 1$,
$D = \text{diag}(w_a/\bar w)$, $T = (1-r)T_\text{clonal} + rT_\text{rec}$. For large $k$, $c_k(a)$ is proportional to the
reproductive value of class $a$. In evonet fitness is a function of $d$, so the classes are exact and $T$ is counted
(`-trans`).

*Check* (`run_grid.py --design transmission`, `analyze_transmission.py`; 9 conditions × 10 runs, $N = 1000$, 40 cohorts per
run followed for 100 generations). Expected contribution after 100 generations, observed (95% CI) / predicted:

| condition | class 1 | class 2 |
|---|---|---|
| μ 2, clonal | 0.04 (0.02–0.06) / 0.14 | |
| μ 2, crossover | 0.56 (0.54–0.58) / 0.58 | |
| μ 2, free | 0.57 (0.56–0.59) / 0.58 | 0.35 (0.31–0.39) / 0.40 |
| μ 0.5, crossover | | 0.31 (0.22–0.39) / 0.44 |
| μ 0.05, free | 0.52 (0.46–0.58) / 0.58 | |

*(revised)* The class-only prediction holds for class 1 with recombination at $\mu = 2$ and for class 0 everywhere (within 0.01).
For other classes and conditions it is too high at long lags. Theorem 4 of the note proves that lumping genotypes into classes
always over-predicts the unfit classes (Jensen). The clonal class-1 failure has a specific cause: 74–76% of class-1 individuals
in clonal runs are control-bit knock-outs (`p_better` = 0.0005 exactly). Their only route back is the same control bit, so
99.94% of them leave no descendants after 100 generations. The genotype-level spine formula predicts 0.048 (normalised to population mean 1; 0.050 unnormalised) where 0.041 is
observed (μ = 2), with nothing fitted.

### 3.3 Inherited fragility, and how recombination limits it

**Result 2d [derived; slope test inconclusive, revised].** Equally fit genotypes differ in fragility: their one-step
prediction $\epsilon_g^{(k)}$ deviates from the class mean (it depends on $k$ through $v_{k-1}$). If fragility is inherited with
regression $\rho$ per line, the deviation of the true contribution is $\Delta c_k(g) \approx A_k\epsilon_g^{(k)}$,
$A_k = (1-\rho^{k-1})/(1-\rho)$, so $A_1 = 0$ and $A_2 = 1$ exactly.

**Recombination operator (exact; Theorem 6 of the note).** With mates in linkage equilibrium, every genotype trait decomposes
into gene-set components $A$, each passed on with factor $(1-r) + r\kappa(A)$, where $\kappa(A) = 2^{-|A|}$ (free) or
$\tfrac12 - \text{span}(A)/(2(n-1))$ (crossover). So fragility persists at most with factor $1 - r/2$ per generation, and its
cumulative effect is at most $2/r$ generations' worth: 4 at $r = 1/2$, 2 under obligate sex. The measured
$\rho_\text{rec}/\rho_\text{clonal} \approx 0.71$ implies that about 70% of the variance in fragility is additive across genes.

**One deleterious allele** (Proposition 8): long-term contribution relative to a fit individual $a(1-q)/(1-aq)$, $q = 1 - r/2$.
Predicted 0.197 / 0.380 / 0.551 / 0.711 at $r$ = 0.1 / 0.25 / 0.5 / 1 (free recombination), observed 0.194 / 0.385 / 0.549 /
0.700, nothing fitted. **[checked]**

*Slope test (revised).* The earlier table compared observed slopes of contribution on $\epsilon_g$ with $A_k$. Both reviews
found problems:

* At $k = 2$ the slope must be 1 under any hypothesis. Observed: 0.70 ± 0.40 (μ 2, clonal), 0.53 ± 0.30 (μ 2, free; excludes 1).
  For μ 2 clonal, observed/$A_k$ is a constant 0.68–0.70 at $k$ = 2, 5, 10, 20: an attenuation of the estimator, not a failure of
  the $\rho$ recursion.
* An instrumental-variable estimator gives systematically lower slopes than OLS (k = 100: 7.4 ± 0.5 against 9.0, μ 2 clonal;
  2.0 ± 0.8 against 2.8, crossover; 1.4 ± 0.9 against 2.0, free; $A_k$ = 9.1, 2.7, 2.7).
* $A_k$ was a mean of $A(\rho)$ over runs; the run-level uncertainty in $\rho$ (±0.016 at μ 0.5 clonal gives $A_{100}$ from 17 to
  35) was not propagated. The recombining μ 0.5 rows (±1.6 to ±2.6) cannot distinguish $A_k$ from 1 or 0.
* A re-run with 10× offspring per individual changed the observed clonal slopes (3.7 / 4.7 at $k$ = 5 / 10, against 2.3 / 4.0) by
  about as much as the theories differ (exact spine slopes 2.44 / 4.12; first-order draft 3.37 / 5.86).

So the qualitative pattern (growth without recombination, a low plateau with it) is seen, but the quantitative test is
inconclusive. It needs more cohorts, both estimators with the $k = 2$ calibration, and propagated uncertainty.

*Size of the effect.* In clonal populations, one fitness class costs a factor of about 25 in long-term contribution; the spread in
fragility among equally fit individuals about 1.6 (most robust fifth 0.46 ± 0.08 and 0.60 ± 0.12 more descendants per head than
the most fragile fifth after 100 generations, μ 0.5 and 2). With recombination the class penalty shrinks to about 2 and fragility
almost vanishes (0.01–0.04).

### 3.4 Two equally fit clones: who wins depends on time

**Result 2e [derived; checked; Theorem 5 of the note].** Without recombination the log odds of two clones change by
$\ln(\bar w_1(t)/\bar w_2(t))$ per generation (exact for infinite $N$). Over the first generations the clone with milder
harmful mutations (higher one-generation transmission, ranked by $U\bar s$) gains. Over $1/\bar s$ to $1/(1-\rho)$ generations
the clone with *fewer* harmful mutations wins, whatever their size (Haldane–Muller; ranked by $U$). If the numbers are equal, the
milder clone keeps a finite head start of $U\,\Delta E[(1-s)/s]$ in log odds.

*Check* (`compete.py`, `compete_timecourse.py`; 150 optimal networks from independent runs, $N = 1000$, $\mu = 0.5$, clonal,
500 vs 500, 20 competitions per pair; predictions from separate runs of each network alone).

* 8 pairs in which one network has both higher one-generation transmission and fewer harmful mutations: it holds 98–100% after
  100 generations (predicted 98–100%).
* 8 pairs in which the measures conflict (network M: higher one-generation transmission, more but milder harmful mutations):
  M's mean share, observed / predicted, is 0.502/0.504, 0.503/0.508, 0.488/0.490, 0.420/0.416, 0.233/0.243, 0.159/0.159 at
  generations 2, 5, 10, 20, 50, 100. At $t = 100$ the spine formula correlates with the observed shares at r = 0.998 over all 16 pairs and 0.990 over the 8
  conflicting pairs. The time course above uses the alone-run Theorem 5 predictor (r = 1.000 and 0.998; `paper2/figures/fig5.py`).

*(revised) What this shows and does not.* The long-run reversal is large and reproducible. The prediction uses each network grown
alone in the same simulator, so the agreement checks the clonal bookkeeping ($\ln\bar w_1/\bar w_2$), not the load mechanism
independently. The predicted short-run advantage of M (0.508 at $t = 5$) is too small to resolve with 20 replicates per pair:
observed 0.503, about 1 SE above 0.5. **No short-run advantage has been detected.** The pairs are extreme pairs chosen for
contrast (an existence result), and the time points are truncations of the same trajectories.

### 3.5 Ideas 1 and 2 are one idea

To first order in $U$ and $r$, an individual's expected offspring fitness is
$E[w_\text{offspring} \mid g] \approx (1-r)[(1-U)w(g) + Uq(g)] + r\,\rho_\text{rec}(g)$, where $\rho_\text{rec}(g)$ is the expected
fitness of recombinants of $g$ with random mates. Idea 1 concerns the mutational part $q(g)$, idea 2 the recombinational part and
the population-level consequences. Both say that selection acts on how well a genotype transmits fitness, a second-order trait.
*[conjecture, supported numerically]* With the mate pool held fixed, recombination is a linear operator and Result 1b would
predict concentration on genotypes with high $\rho_\text{rec}$ (`math/network_dynamics.md` finds this, set mainly by $r$).

*Positioning.* Prior work: van Nimwegen et al. (1999), neutral networks; Wilke et al. (2001), survival of the flattest; Azevedo et
al. (2006), sex selects for robustness; Martin & Wagner (2009), cis-regulatory complexes under recombination; Klug, Park & Krug
(2019), recombination on mesa landscapes; Smerlak (2021), evolution maximises reproductive value. New here:

* the spine formula for fitness transmission in a regulatory-network model and its parameter-free checks;
* the time course of who wins between equally fit genotypes (milder harmful mutations short term, fewer long term);
* the recombination operator that caps the inheritance of fragility at $2/r$ generations;
* finite-population corrections (2.3, 2.6);
* survivor conditioning and the robustness cost of future routes (2.4).

### 3.6 Clustering of interacting genes

With one crossover point among $n-1$ positions, genes $i$ and $j$ are separated with probability $|i-j|/(n-1)$.
*[conjecture]* Selection should concentrate strong interactions between nearby genes, as modifier theory predicts for
recombination modifiers (Altenberg & Feldman 1987; Altenberg, Liberman & Feldman 2017). **P3.1:** `adj_ratio` > 1 only under
crossover recombination; free recombination and no recombination are controls. Untested.

## 4. Tests with real data

| prediction | what to measure | data (status) |
|---|---|---|
| Result 0, P-D1: regulatory neutrality rises with the number of sites; bimodal DFE | single-mutant effects against promoter or enhancer length | Vaishnav et al. 2022 promoter model (public) |
| P9 (idea 1): natural sequences have fewer harmful mutations than random ones of matched function, mostly large-effect | fraction of large-effect single mutants, natural vs random of matched expression | Vaishnav et al. 2022 measured test library. **Done** (`experiments/realdata/FINDINGS.md`): 80-bp native fragments are not more robust (EL-matched non-robust fraction +0.033 [+0.007, +0.058] higher in natives; −0.001 [−0.034, +0.026] after adjusting for GC); a native advantage above ~0.03 (20%) is excluded; the assay detects designed robust vs fragile sequences (−0.124). Weak evidence against P9: fragments out of context, and selected robustness needs large N·u |
| idea 1: is the wild type more robust than its equally fit neighbours? | paired double-mutant test | GFP orthologs. **Done:** among equally fit neighbours no consistent effect (+0.013 in ppluGFP2, ≈ 0 in two, −0.020 in cgreGFP, after correcting regression to the mean); the excess over all neutral neighbours grows with how much the neighbour dims the protein (threshold signature). In the network model the same statistic is ≈ 0 in absolute terms (|D| ≤ 0.0013) even under strong selection for robustness, and relative to the harmful rate it is lower in evolved genotypes than in the neutral-walk null, so it does not test idea 1. Idea 1's signature is ν above a matched null, which the GFP data lack |
| Theorem 4 (2.2): equally functional backgrounds differ in fragility, mainly by the number of harmful mutations | per-background DFE | four GFP orthologs, Gonzalez Somermeyer et al. 2022. **Done** (`experiments/realdata/FINDINGS.md`): ν differs by up to 0.16 between backgrounds; the mildness term is 8·10⁻⁶–3·10⁻⁴ of the count term at U = 1, small mainly because of the 1/L factor. Consistent, not a test (no competitions) |
| P-D2: deleterious regulatory mutations combine antagonistically or additively | double-mutant epistasis in promoters | Lagator et al. 2017: **fails** as written (λ PR without CI: 40 of 49 harmful pairs synergistic). The model's Boolean output cannot represent graded within-element effects, the source of this synergy. A post-hoc hypothesis H-D2′ (no synergy between different genes) is *consistent* with Kemble et al. 2020 (araA × araB promoters: 0 significantly synergistic harmful pairs in Env1–3; mean antagonism over araB alleles p = 0.018 in Env3, 0.13 in Env2), but not a test: the antagonism has a generic pathway explanation (shared flux, loss-of-function plateau), whereas the model predicts additivity for different genes (Prop. 9). Kemble also shows sign epistasis in about 7–28% of pairs against ≤ 0.2% in the model. Neutral pairs: 0 of 35 and 0 of 21 harmful, uninformative about the 1% bound. Costanzo et al. 2016 yeast double deletions (Prop. 9 directly): harmful × harmful pairs in different modules are centred on ε = 0 on the log scale (median −0.003, as neutral pairs) with the same sign balance of significant calls as neutral pairs (61% vs 60% negative); replicate noise (r = 0.42) prevents estimating the additive fraction; on an additive growth-rate scale they are mostly antagonistic (63%). Complete losses in one non-essential complex mask each other (26% positive vs 6% negative, the collapse case); partial losses (TS alleles) in essential complexes are synergistic (68% negative), outside the Boolean model |
| Result 2e: robust (fewer harmful mutations) genotypes win long competitions under mutagenesis; mild ones win short ones | competitions over > 30 generations | VSV, Sanjuán et al. 2007: competitions ran about 4–8 generations, and the difference in deleterious rate was not significant. A prediction for a new experiment |
| Results 2a–2b: transmission of fitness through recombination | segregant fitness on parental fitness | yeast BY × RM: Bloom et al. 2013, 2015; Nguyen Ba et al. 2022 (public) |
| Result 2b: recombination changes the response to selection | sexual vs asexual populations | McDonald et al. 2016 |
| P3.1: interacting genes cluster where crossovers would separate them | genomic distance of interacting gene pairs | yeast genetic-interaction map, recombination maps; precedent Pál & Hurst 2003 |
| fitness is heritable in nature | additive genetic variance in fitness | Bonnet et al. 2022, 19 wild populations |

## 5. Next steps

1. Idea 1: runs from random optimal genotypes for the $tU$ clock; shifts applied to equilibrium populations (P7); competitions
   between optimal networks matched on $\nu$ (P5); a finite-$N$ correction for $\Delta\nu$ (2.3).
2. Idea 2: more cohorts for the fragility slope; report OLS and IV with the $k = 2$ calibration and propagated uncertainty.
3. `-p 2` runs for P-E1.
4. Real-data analyses (Section 4).

## References

Checked against PubMed or publisher records (abstracts only for most):

* van Nimwegen, Crutchfield & Huynen 1999, PNAS. doi:10.1073/pnas.96.17.9716
* Wilke et al. 2001, Nature. doi:10.1038/35085569
* Sella & Hirsh 2005, PNAS. doi:10.1073/pnas.0501865102
* Azevedo et al. 2006, Nature. doi:10.1038/nature04488
* Forster, Adami & Wilke 2006, J Theor Biol. doi:10.1016/j.jtbi.2006.06.020 *(the "$N\mu \gtrsim 30$" threshold quoted in the
  earlier version is not verified; removed until checked against the full text)*
* Ciliberti, Martin & Wagner 2007, PNAS. doi:10.1073/pnas.0705396104
* Sanjuán et al. 2007, PLoS Genet. doi:10.1371/journal.pgen.0030093
* Martin & Wagner 2009, Genetics. doi:10.1534/genetics.109.104174
* Frank 2012, J Evol Biol. doi:10.1111/j.1420-9101.2012.02498.x
* Bloom et al. 2013, Nature. doi:10.1038/nature11867 ; Bloom et al. 2015, Nat Commun. doi:10.1038/ncomms9712
* McDonald, Rice & Desai 2016, Nature. doi:10.1038/nature17143
* Lagator et al. 2017, eLife. doi:10.7554/eLife.25192
* Klug, Park & Krug 2019, PLoS Comput Biol. doi:10.1371/journal.pcbi.1006884
* Kemble et al. 2020, Sci Adv. doi:10.1126/sciadv.abb2236
* Smerlak 2021, J Theor Biol. doi:10.1016/j.jtbi.2021.110699
* Gonzalez Somermeyer et al. 2022, eLife. doi:10.7554/eLife.75842
* Vaishnav et al. 2022, Nature. doi:10.1038/s41586-022-04506-6
* Nguyen Ba et al. 2022, eLife. doi:10.7554/eLife.73983
* Bonnet et al. 2022, Science. doi:10.1126/science.abk0853
* Papadadonakis, Kioukis, Karageorgiou & Pavlidis 2024, PeerJ. doi:10.7717/peerj.17918
* Chapel & de Boer 2026, Genome Biol Evol. doi:10.1093/gbe/evag196
* Altenberg & Feldman 1987, Genetics. doi:10.1093/genetics/117.3.559 ; Altenberg, Liberman & Feldman 2017, PNAS.
  doi:10.1073/pnas.1619655114
* Pál & Hurst 2003, Nat Genet. doi:10.1038/ng1111
* Huerta-Sanchez & Durrett 2007, Theor Popul Biol. doi:10.1016/j.tpb.2006.10.006

Standard references, not re-verified here: Kondrashov (1988) Nature 336:435–440; quasi-stationary distributions in continuous
time, Darroch & Seneta (1967) J Appl Probab 4:192–196; review van Doorn & Pollett (2013) Eur J Oper Res 230:1–14.
