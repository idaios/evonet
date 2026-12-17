# Theory for evonet: neighbourhoods, transmission of fitness, and the genotype–phenotype map

Working notes for the second paper. Status of each result:
**[derived]** = derivation below, under the stated assumptions;
**[checked]** = also verified numerically (script named);
**[conjecture]** = argument only, to be derived properly or tested.
References marked *(to verify)* have not yet been checked against the literature.

## 0. Setting and notation

* Haploid Wright–Fisher population of constant size $N$. Genotype $g \in \{0,1\}^L$;
  in evonet $L = 2 n b$ ($n$ genes, two regions of $b$ bits each).
* Development $g \mapsto$ attractor $\mapsto$ fitness $w(g)$.
* Mutation: each offspring receives $\text{Poisson}(U)$ point mutations. A single
  mutation moves $g \to g'$ with probability $K(g,g')$. In evonet every bit has a fixed
  flip probability, independent of its current value, so **$K$ is symmetric**:
  $K(g,g') = K(g',g)$. Per-generation kernel, for small $U$: $M = (1-u)I + uK$ with
  $u \approx U$.
* Neighbourhood quantities of a genotype (all measured by `-neigh`):
  * neutrality $\nu(g) = \sum_{g'} K(g,g')\,\mathbf 1[w(g') = w(g)]$;
  * **neighbourhood quality** $q(g) = \sum_{g'} K(g,g')\,w(g')$, the expected fitness of
    a random single mutant (`neigh_mean_fitness`). This is the user's notion: a
    neighbourhood can be better than another without containing fitter genotypes.

## 1. The genotype–phenotype map: neutrality grows with region length

**Result 0 [derived, heuristic; checked].** For random networks, the probability that a
random binding-bit mutation changes fitness scales as $c/(b-1)$, with $c$ of order
$\sqrt n$ and only weakly dependent on $b$.

*Argument.* $W_{ij} = \pm\,\text{popcount}$ of shared binding bits. For random regions,
$|W_{ij}| \sim \text{Bin}(b-1, 1/4)$, so the input sum of gene $i$,
$h_i = \sum_j W_{ij}s_j$, has a standard deviation of order $\sqrt{n}\,(b-1)/4$. One bit
flip changes $h_i$ by $O(1)$ for each affected partner. The phenotype changes only if
some $h_i$ crosses 0. That has probability (density of $h_i$ at 0) × (size of the
change) $= O\!\big(1/(b-1)\big)$.

*Check.* evonet, $n = 10$, 400 random genotypes per value of $b$, `-generations 0 -neigh 400 -p_ctrl 0`:

| $b$ | 3 | 4 | 6 | 8 | 11 | 16 | 21 | 31 |
|---|---|---|---|---|---|---|---|---|
| P(fitness changes) | .104 | .086 | .058 | .045 | .034 | .019 | .014 | .014 |
| × $(b-1)$ | .21 | .26 | .29 | .31 | .34 | .29 | .29 | .41 |

**Consequences.**
1. A genome-wide mutation rate $U$ acts on the phenotype as an effective rate
   $U_\text{eff} \approx U\,c/(b-1)$. At $b = 30$, over 98% of mutations are neutral by
   construction.
2. **EvoNET 2024, Fig. 6** compared the network with a model in which every mutation
   changes the phenotype, at equal $U$. Most of the "mutational buffering" attributed to
   the network is this factor $c/(b-1)$. A fair comparison sets the two models at equal
   $U_\text{eff}$, or reports both scales.
3. This robustness of the map holds before any evolution happens. The evolved robustness
   that ideas 1–2 are about must be measured *relative to* it. This is why the
   neutral-walk null (same fitness, same map) is needed.

## 2. Idea 1: populations concentrate on genotypes with better neighbourhoods

Let $S$ be a set of genotypes of equal fitness $w_0$ (a neutral set), and $R$ the
genotypes of lower fitness reachable from it.

### 2.1 Monomorphic regime ($NU \ll 1$): no neighbourhood effect

**Result 1a [derived].** Under weak mutation, the stationary distribution of the
population over genotypes depends on a genotype only through its fitness. In particular,
it is uniform within a connected neutral set. Neighbourhood quality plays no role.

*Derivation.* For $NU \ll 1$ the population is almost always monomorphic, and evolution
is a sequence of substitutions. The rate from $g$ to $g'$ is

$$
r(g\to g') = N\,u\,K(g,g')\;\pi_\text{fix}(g\to g') ,
$$

where $\pi_\text{fix}$ depends only on $w(g'), w(g)$ and $N$. With $K$ symmetric and
$\pi_\text{fix}(g\to g')/\pi_\text{fix}(g'\to g) = \Phi(w(g'))/\Phi(w(g))$ for a function
$\Phi$, detailed balance holds with stationary distribution $\propto \Phi(w(g))$. For
Wright–Fisher or Moran processes, $\Phi(w) \approx w^{\,c N}$ with $c$ of order 1
(Sella & Hirsh 2005). The distribution is a function of $w(g)$ alone. On a
neutral set, $\pi_\text{fix} = 1/N$ in both directions, so the walk is symmetric and the
stationary distribution is uniform on each connected component.

*Remark.* evonet's neutral-walk null (`-null_walk`) samples exactly this distribution:
uniform on the connected set of genotypes with the fitness of the sampled individual.
So **population − null** measures the departure from the monomorphic regime.

### 2.2 Polymorphic regime ($NU \gg 1$): neighbourhood quality is selected

In the infinite-population limit the genotype frequencies follow
$x_{t+1} \propto M W x_t$ with $W = \text{diag}(w)$, and the equilibrium is the Perron
vector of $MW$ (quasispecies).

**Result 1b [derived; checked].** Write $K_{SS}, K_{SR}, K_{RS}$ for the blocks of $K$
and assume every $h \in R$ has $w_h < w_0$. Restricted to $S$, the equilibrium
distribution is, up to $O(u^2)$, the Perron vector of

$$
A(u) \;=\; K_{SS} \;+\; u\,K_{SR}\,\Phi\,K_{RS},\qquad
\Phi = \text{diag}\!\left(\frac{w_h}{w_0 - w_h}\right)_{h\in R}.
$$

*Derivation.* Block form of $\lambda x = MWx$ with $M = (1-u)I + uK$. Eliminating
$x_R$ (Schur complement) gives

$$
\lambda x_S = \Big[(MW)_{SS} + (MW)_{SR}\big(\lambda I - (MW)_{RR}\big)^{-1}(MW)_{RS}\Big]x_S .
$$

Here $(MW)_{SS} = w_0[(1-u)I + uK_{SS}]$, $(MW)_{SR} = uK_{SR}W_R$, $(MW)_{RS} = u w_0 K_{RS}$
and $(MW)_{RR} = (1-u)W_R + uK_{RR}W_R$. The eigenvalue is $\lambda = w_0 + O(u)$, so
$(\lambda I - (MW)_{RR})^{-1} = \text{diag}(1/(w_0 - w_h)) + O(u)$. The bracket is
therefore $w_0\big[(1-u)I + u\,(K_{SS} + u K_{SR}\Phi K_{RS}) + O(u^3)\big]$. Its
eigenvectors are those of $A(u)$ up to $O(u^2)$, given an $O(1)$ spectral gap of $K_{SS}$.

*Interpretation.*
* **Order 1:** only neutral connectivity matters. This recovers van Nimwegen et al.
  (1999): the population sits where the neutral set is most connected, so it becomes
  more robust than the set's average.
* **Order $u$:** the user's idea. A genotype gains weight through *non-neutral*
  neighbours, each counted by $\phi(h) = w_h/(w_0 - w_h)$. This weight grows without
  bound as $w_h \to w_0$. Neighbours that are only slightly worse, which is a better
  neighbourhood in the user's sense, pull the population toward $g$, with no fitter
  genotype involved. Mechanism: mutant offspring in a mild neighbourhood survive long
  enough for their lineage to mutate back into $S$.

*Relation to reproductive value.* $K$ is symmetric, so the left Perron vector of $MW$
is $Wx$: Fisher's reproductive value of a genotype is $\propto w(g)\,x(g)$. On a
neutral set ($w = w_0$) the equilibrium distribution and the reproductive value
coincide. Smerlak (2021) shows that quasispecies populations move toward peaks of
genotypic reproductive value rather than fitness or flatness. Result 1b is an explicit,
perturbative form of that statement for neutral sets: it names which neighbours count
and by how much ($\phi$). It also shows the effect vanishes in the monomorphic regime
(Result 1a). Forster, Adami & Wilke (2006) found that selection for robustness on a
neutral network needs $N\mu \gtrsim 30$ even for small $N$. The transition between 1a
and 1b is the same phenomenon.

*Check* (`theory/check_neutral_eigen.py`). Random landscape on $\{0,1\}^{12}$, 35% of
genotypes at $w_0 = 1$, the rest uniform on $[0.3, 0.97]$. Halving $u$ divides the order-0
error by ≈2 (error $\propto u$) and the order-1 error by ≈3.7 (→4, error $\propto u^2$).
Within $S$, the equilibrium weight correlates with $q(g)$ (0.38–0.64). The mean $q$ is
0.796 in the population versus 0.767 under the uniform null ($u = 0.05$).

### 2.3 While adapting: populations sit where the exits are fewest

Results 1a and 1b are about equilibrium. When a fitter genotype is reachable from the
plateau $S$, there is no equilibrium on $S$: populations leave it. The populations still
on $S$ at a given time are therefore a *selected* subset: the ones that have not found an
exit.

**Result 1c [derived; checked].** In the monomorphic regime, let $b(g)$ be the
(mutation-weighted) number of beneficial neighbours of $g \in S$, and $\kappa = N\pi_\text{fix}(s)$
the fixation probability of a beneficial mutant relative to a neutral one ($\approx 2Ns$).
Conditioned on not having left $S$, the population converges to the quasi-stationary
distribution $\nu$, the Perron vector of the symmetric sub-generator

$$
Q \;=\; A_S \;-\; \kappa\,\tfrac{u}{L}\,\text{diag}(b),
$$

where $A_S$ is the generator of the neutral walk on $S$ (rate $u/L$ per neutral neighbour). Then

$$
E_\nu[b] \;=\; \frac{-\lambda_\text{max}(Q)}{\kappa u/L} \;\le\; \bar b_S \;=\; \frac{1}{|S|}\sum_{g\in S} b(g),
$$

with equality only if $b$ is constant on $S$. The rate of escape from the plateau is
$\kappa (u/L) E_\nu[b]$, lower than the rate $\kappa (u/L)\bar b_S$ that the uniform
(neutral-walk) null would predict.

*Proof.* $A_S$ is symmetric with zero row and column sums, so $Q$ is symmetric and its Perron
vector $\nu \ge 0$ is both its left and right eigenvector. Multiplying $Q\nu = \lambda\nu$ by
$\mathbf 1^\top$ and using $\mathbf 1^\top A_S = 0$ gives $-\kappa (u/L)\, b^\top \nu = \lambda\, \mathbf 1^\top \nu$,
i.e. $E_\nu[b] = -\lambda/(\kappa u/L)$. By the Rayleigh principle
$\lambda = \max_v v^\top Q v / v^\top v \ge \mathbf 1^\top Q \mathbf 1/|S| = -\kappa (u/L)\bar b_S$. $\square$

*How strong.* The bias is set by $\kappa$ against the mixing rate of the neutral walk. With
$Ns \gg 1$, $\kappa$ is large, and $\nu$ concentrates on the part of $S$ without exits.
The neutral-walk null has no such conditioning, so **population − null in $P(\text{better})$
is negative while a population is adapting**, whatever the neighbourhood structure.

*Check* (`theory/check_qsd.py`). Random three-level landscape on $\{0,1\}^{12}$, $|S| \approx
2800$, $N = 1000$, $s = 0.05$ ($\kappa = 95$). The identity $E_\nu[b] = -\lambda/(\kappa u/L)$
holds to all printed digits. In Gillespie simulations, the populations still on $S$ at time
$3/|\lambda|$ (about 5% of them, as predicted) have mean $b$ = 0.001–0.004, against 0.002–0.0025
under $\nu$ and 0.036–0.048 under the uniform null: a 15–20-fold depletion of exits.

*Consequence for idea 1.* Two opposite forces act on where a population sits on a neutral set:

* **deleterious neighbours** remove offspring, which pushes the population toward robust
  genotypes (Result 1b; needs $NU \gg 1$ or recombination, see 2.4);
* **beneficial neighbours** remove whole populations from the plateau once used, which
  leaves the survivors in exit-poor regions (Result 1c; any $NU$).

So "better neighbourhoods" in the sense of more robust are selected. Neighbourhoods with
more routes upward are not, under a fixed environment: the routes are used, not
accumulated. That sense of idea 1 can only hold with *changing* environments, where the
routes upward are created by the shift rather than found by the population (P1.3, tested
in 2.4).

### 2.4 Grid results (`experiments/run_grid.py`, 36 conditions × 20 runs)

$n = 10$ genes, 10 bits, $s = 5$, $p = 1$, 5000 generations, burn-in 1000, null walk 10 000
proposals. Population − null, mean over runs (95% CI):

* **Constant environment, no recombination.** Mean mutant fitness: +0.0001 (−0.008, +0.008)
  at $N\mu = 0.5$; +0.005 / +0.006 at $N\mu = 5$ (CIs touch 0); +0.014 to +0.015 at $N\mu \ge 50$.
  **P1.1 confirmed**: Result 1a below $N\mu \approx 1$, Result 1b above.
* **Constant environment, recombination (crossover or free, $r = 0.5$).** +0.010 to +0.017 in
  all six $N\mu$ conditions, including $N\mu = 0.5$. The difference is almost all
  fewer deleterious neighbours (`neigh_worse` −0.02 to −0.04). Not covered by 1a/1b, which
  assume clonal reproduction, but expected: Azevedo et al. (2006) showed in a Wagner-type
  network model that recombination imposes selection for genetic robustness (recombinants
  are "mutants" of their parents, and survive only if both parents' networks tolerate the
  exchange). Our result is the neighbourhood-level version of theirs. A theory for it would
  extend 1b with a recombination operator in place of $K$ (open; see 3.3).
* **Shifting environment (2 of 6 key genes flipped every 250 generations).**
  $P(\text{better})$: population − null is −0.005 to −0.022 for $\mu \le 0.05$ at every time
  since the shift: **Result 1c**. At $\mu = 0.5$ it is +0.001 to +0.008. A likely
  contribution to the positive values is back-mutation: at high $\mu$ many sampled
  individuals carry a recent deleterious mutation, whose reversion counts as "better".
* **By time since the shift** (`--design phase`: 18 shifting conditions × 20 runs, stats every
  25 generations, 1000 random double mutants per genotype; `experiments/analyze_phase.R`).
  * For $\mu \le 0.05$, population − null is negative 25–225 generations after a shift, for
    single mutants (−0.001 to −0.021), double mutants (−0.003 to −0.035) and "staged" routes
    (neutral first step, fitter double mutant; −0.001 to −0.016). Two steps do not rescue
    the "more routes upward" sense of idea 1: drift-accessible routes are depleted too.
  * One generation after a shift, without recombination and with $N = 1000$, the sign is
    reversed or zero (single mutants +0.005 [+0.000, +0.009] at $\mu = 0.05$; double +0.008).
    The depletion is built *after* the shift, within 25 generations, as Result 1c predicts:
    the conditioning on "not yet escaped" starts at the shift.
  * At $\mu = 0.5$ the differences are positive and largest near the optimum, where the null
    has almost no fitter neighbours. This fits back-mutation of individuals carrying a
    recent deleterious mutation (to check: restrict to individuals at the modal fitness).

### 2.4b Two equally fit places, both with only deleterious neighbours

The cleanest form of idea 1: places A and B have the same fitness, no fitter neighbours,
and only deleterious ones, mild around A ($1-s_A$) and severe around B ($1-s_B$).
Where does the population end up?

**Result 1d [derived; checked].**
1. *Monomorphic regime:* no preference. Mild neighbours make A easier to leave, but
   equally easier to enter (detailed balance, Result 1a).
2. *Mutant clouds, no recombination:* each place is a quasispecies with growth rate
   $\lambda = \rho(MW)$. For a peak with $L$ mutable sites and genome mutation rate $u$,
   $\lambda \approx 1 - u + \frac{u^2}{L}\frac{1-s}{s}$. The load $u$ is the same for both
   places (Haldane–Muller); only back-mutation of long-lived mild mutants differs. The two
   places compete like genotypes with
   $\sigma = \ln(\lambda_A/\lambda_B) \approx \frac{u^2}{L}\left[\frac{1-s_A}{s_A} - \frac{1-s_B}{s_B}\right]$,
   so from equal frequencies $P(\text{A wins}) \approx 1/(1+e^{-N\sigma})$. Second order in $u$:
   weak unless $u$ or $N$ is large.
3. *With recombination:* $\lambda$ is the equilibrium mean fitness of the recursion with
   recombination (exact over Hamming classes, because mutant positions are exchangeable).
   Recombination changes $\sigma$ only through epistasis. When multiple mutants are bad
   whatever the place, mild single mutants mean strong synergistic epistasis around A,
   which recombination purges efficiently (Kondrashov 1988). Then $\sigma$ is much larger,
   roughly first order in $u$. Without epistasis (multiplicative fitness) the deterministic
   $\sigma$ does not depend on $r$.

*Check* (`theory/toy_twoplace.c`, `theory/check_twoplace.py`; output in
`theory/check_twoplace.out`). $L = 20$, $s_A = 0.05$, $s_B = 0.5$, double and higher
mutants at fitness 0.05; free recombination within a place; 400 replicates per row.

| $N$ | $u$ | $r$ | $\sigma$ | predicted $P(A)$ | simulated $P(A)$ (95% CI) |
|---|---|---|---|---|---|
| 300 | 0.01 | 0 | 9.0e-5 | 0.51 | 0.50 (0.45–0.54) |
| 1000 | 0.01 | 0 | 9.0e-5 | 0.52 | 0.51 (0.46–0.55) |
| 100 | 0.1 | 0 | 7.7e-3 | 0.68 | 0.63 (0.58–0.68) |
| 300 | 0.1 | 0 | 7.7e-3 | 0.91 | 0.84 (0.80–0.87) |
| 1000 | 0.1 | 0 | 7.7e-3 | 1.00 | 1.00 |
| 300 | 0.01 | 0.5 | 1.7e-3 | 0.62 | 0.60 (0.55–0.65) |
| 1000 | 0.01 | 0.5 | 1.7e-3 | 0.84 | 0.82 (0.78–0.86) |
| 100 | 0.1 | 0.5 | 2.7e-2 | 0.94 | 0.92 (0.90–0.95) |
| controls $s_A = s_B$ | 0.5 | 0, 0.5 | 0 | 0.50 | 0.48, 0.50 |

With recombination the prediction is accurate. At $u = 0.01$ recombination makes the
preference about 18 times stronger ($\sigma$ 1.7e-3 vs 9e-5). Without recombination the
simulations fall somewhat short of the prediction at intermediate $N\sigma$.

*Multiplicative control* (no epistasis). Deterministic $\sigma$ = 8.91e-3 ($r = 0$) and
8.96e-3 ($r = 0.5$): unchanged, as predicted. Simulated at $N = 300$, $u = 0.1$: 0.77 without and
0.91 with recombination, against 0.94 predicted for both. So there is a second, finite-$N$
effect: asexual mutant clouds drift more than $N$ suggests, plausibly because only
their unmutated core leaves long-term descendants (background selection lowers the
effective size). Recombination removes most of it. *[Not yet derived.]*

*Answer to the question.* The population ends up at the place with the milder neighbours,
but only if it carries mutants. The preference is second order in $u$ for asexuals and much
stronger with recombination when epistasis is synergistic, which in GRNs (where most
double mutants of a working network fail) is the usual case (Azevedo et al. 2006).

### 2.5 Predictions for idea 1

*Status after the grids.* P1.1 confirmed. "Better neighbourhood" in the sense of more robust
(milder mutant fitness distribution) holds for $NU \gg 1$ and, with recombination, at all
$NU$ tested. In the sense of more routes to fitter genotypes it fails, and Result 1c says
why. Result 1c gives a new, testable prediction:

* **P1.4** Genotypes found in evolving (or natural) populations have *fewer* beneficial
  single and double mutants than random genotypes of the same fitness, and they leave
  their fitness plateau more slowly than such random genotypes would, by the factor
  $E_\nu[b]/\bar b_S$. Data: deep mutational scans of natural versus designed or random
  sequences of matched function (e.g. the Vaishnav et al. promoter model).

* **P1.1** $\Delta q = \bar q_\text{pop} - \bar q_\text{null} \approx 0$ for $NU \ll 1$. It
  rises with $NU$ to the quasispecies value for $NU \gg 1$. *(Tested by the grid:
  `neigh_mean_fitness − null_mean_fitness` against $N\mu$.)*
* **P1.2** In the polymorphic regime $\Delta q$ has two parts:
  * a neutral part, more neutral neighbours, appearing at order 1;
  * a "mild neighbours" part, deleterious neighbours with smaller effects, appearing at
    order $u$.

  The first shows as a lower `neigh_worse`; the second as a shift of the deleterious
  effects toward 0.
* **P1.3** *[conjecture]* In a changing environment, the order-$u$ term includes
  neighbours that *become* beneficial after a shift. Populations with a larger $\Delta q$
  before a shift should re-adapt faster after it.
* The transition between regimes is set by $NU$ relative to the neutral set's structure.
  A finite-$N$ theory, for example a branching-process or diffusion treatment of
  excursions out of $S$, is open.

## 3. Idea 2: fitness is an inherited trait, and recombination lowers its transmission

### 3.1 Breeder's equation for fitness itself

**Result 2a [derived].** Let $\beta$ be the regression slope of offspring fitness on
parent fitness (mid-parent for recombinants), over the selected parents. Then the expected
one-generation change in mean fitness is

$$
\Delta\bar w = \beta\,\frac{V_w}{\bar w} \;-\; \ell ,
$$

where $V_w$ is the fitness variance, $V_w/\bar w$ the selection differential on fitness,
and $\ell$ the transmission loss: the expected fitness deficit of the offspring of a
parent of mean fitness, caused by mutation and recombination. With a fraction $r$ of
recombinant offspring, $\beta = (1-r)\beta_c + r\beta_r$.

*Derivation.* Parents are drawn with probability $\propto w_i$, so their mean fitness is
$\bar w + V_w/\bar w$. This also holds for the mean of two independently drawn parents.
Linear regression gives $E[w' \mid \text{parents}] = a + \beta\,w_\text{(mid-)parent}$.
Averaging gives $E\bar w' = a + \beta(\bar w + V_w/\bar w)$. Define
$\ell = \bar w - (a + \beta\bar w)$. This is the Price equation written as Fisher's
theorem plus a transmission term (Price; see Frank 2012).

*Consequence.* At a stationary state $\beta V_w/\bar w = \ell$. The variance in fitness
that selection can use is limited by how well fitness is transmitted. evonet measures
$\beta$ (`po_slope`), $V_w$ and $\bar w$. $\ell$ requires the regression intercept
*(column to add)*.

### 3.2 Long-term fitness of an individual

**Result 2b [derived].** Let $\delta = w/\bar w - 1$ be an individual's relative fitness
deviation, and let pedigree contributions be counted as in `-lineage` (1 per clonal
offspring, 1/2 per parent of a recombinant). In a stationary population, to first order
in the deviations, the expected contribution of the individual to the generation $k$
steps later is

$$
c_k(\delta) \;=\; 1 + \delta\,\frac{1-\beta_*^{\,k}}{1-\beta_*},\qquad
\beta_* = (1-r)\,\beta_c + r\,\frac{\beta_r}{2}.
$$

*Derivation.*
1. **Weight passed back in one generation.** Our individual is chosen as first parent
   $(1+\delta)$ times in expectation, and as second parent $r(1+\delta)$ times. A
   clonal offspring passes back weight 1. A recombinant passes back weight 1/2 to each
   parent.
2. **Offspring deviations.** A clonal offspring has expected deviation $\beta_c\delta$.
   A recombinant has $\beta_r(\delta + \delta_\text{mate})/2$. The mate's
   $E\,\delta_\text{mate} = V_w/\bar w^2$ is second order and is dropped.
3. **Recursion.** Hence
   $c_k(\delta) = (1+\delta)\big[(1-r)\,c_{k-1}(\beta_c\delta) + r\,c_{k-1}(\beta_r\delta/2)\big]$.
   With $c_k = 1 + A_k\delta + O(\delta^2)$ this gives $A_k = 1 + \beta_* A_{k-1}$ and
   $A_0 = 0$.

*Interpretation (the user's point that fitness should be "accounted for" as an inherited
trait).*
* **Long-term advantage.** The selective advantage of a fitness deviation, summed over
  the future, is $\delta/(1-\beta_*)$, not $\delta$. Heritability of fitness amplifies
  selection.
* **Recombination halves transmission.** It lowers $\beta_*$ twice. Co-adapted
  combinations break ($\beta_r < \beta_c$, epistasis). And a recombinant carries only
  half of the individual's genome, which gives the factor 1/2 even with perfectly
  additive fitness.
* **Who wins in the long run.** Under recombination, today's fittest individuals have a
  smaller long-term edge. Lineages that transmit fitness better are favoured, which is
  second-order selection on transmission.

*Check, and the limits of the first-order form.* Same population (seed 11, $N = 1000$,
$\mu = 0.5$, constant environment), lineage slope observed vs predicted:

| lag $K$ | 1 | 2 | 5 | 20 |
|---|---|---|---|---|
| no recombination: observed / predicted | 0.95 / 1 | 1.74 / 1.97 | 2.41 / 4.76 | 3.48 / 17.5 |
| crossover 0.5: observed / predicted | 1.00 / 1 | 1.32 / 1.70 | 2.28 / 2.81 | 1.97 / 3.79 |

At $K = 1$ the result is exact ($c_1 = 1 + \delta$), and the simulation agrees. For larger
$K$ the linearisation fails, because it needs $K|\delta| \ll 1$. Fitness distributions
at mutation–selection balance are strongly skewed, with a tail of deleterious mutants: a
lineage with $\delta = -0.2$ leaves $0.8^{20} \approx 0.01$ descendants after 20
generations, not the negative number the linear formula gives. The dropped term in the
recursion is $A_{k-1}\beta_*\delta^2$. Its contribution to the slope,
$\propto E[\delta^3]/\mathrm{Var}(\delta)$, is negative for negatively skewed fitness.

**Result 2c [derived].** Without linearising: let $T(a \to b)$ be the probability that
an offspring of a parent in fitness class $a$ falls in class $b$ (mutation and
recombination; mean field for the mate). Let $D = \text{diag}(w_a/\bar w)$. In a
stationary population, the expected contributions after $k$ generations are

$$c_k = (D\,T)^k\,\mathbf 1 ,$$

and for large $k$, $c_k(a) \propto v(a)$, where $v$ is the right Perron vector of $DT$
(its eigenvalue is 1 when the mean fitness is stationary):
**Fisher's reproductive value of fitness class $a$**. The long-term fitness of an
individual is its reproductive value, not its fitness. Recombination enters through $T$.
This links idea 2 to Result 1b and to Smerlak (2021): both are statements about
reproductive value, of genotypes (idea 1) and of fitness classes under transmission
(idea 2).

In evonet fitness is a function of the number of mismatches $d$, so the classes are exact and
$T$ is counted, not binned (`-trans`). For an individual of class $a$, as first or second parent,
$T = (1-r)T_\text{clonal} + r\,T_\text{rec}$, where $T_\text{rec}(a\to\cdot)$ is the class
distribution of recombinants with one parent in $a$.

*Assumption.* Fitness class is Markov: given the parent's fitness, its genotype carries no
further information about its descendants. Idea 1 says this is false, because genotypes of
equal fitness differ in fragility. Result 2d treats the correction.

**Result 2d [derived, first order; checked].** Let $h_g(b)$ be the probability that an
offspring of genotype $g$ (class $a$) falls in class $b$. If only class mattered from the
offspring on,
$$c_k(g) = \frac{w_a}{\bar w}\sum_b h_g(b)\,v_{k-1}(b),\qquad v_k = (DT)^k\mathbf 1 .$$
Write $\epsilon_g$ for the deviation of this one-step prediction from the mean of equally fit
individuals. If fragility is inherited with regression $\rho$ per parental line, each later
generation adds a further $\rho$-fold share, and the deviation of the true contribution is
$$\Delta c_k(g) \approx A_k\,\epsilon_g,\qquad A_k = \frac{1-\rho^{\,k-1}}{1-\rho}.$$
This has the form of Result 2b with fragility in place of fitness. A recombinant passes back
weight 1/2 to each parent, so $\rho = (1-r)\rho_c + r\rho_r/2$. At $r = 1/2$, $\rho \le 3/4$ when
$\rho_c, \rho_r \le 1$, so $A_\infty \le 4$: **recombination caps how long a lineage profits from
being robust at about four generations' worth**. In clonal lineages $\rho \approx 1$ and the
advantage accumulates. At $k = 1$ fragility has no effect: only the parent's own fitness counts.

*Two equally fit clones.* Let $\bar w_i(t)$ be the mean fitness at generation $t$ of a population
founded by genotype $i$ alone. Without recombination the log odds of the two clones change by
$\ln(\bar w_1(t)/\bar w_2(t))$ per generation (exact for infinite $N$). The first terms are the
difference in one-generation transmission; later terms approach the difference in load. Since
load depends on the rate $u\,p_\text{worse}$ of harmful mutations and not on their severity
(Haldane–Muller), **one-generation transmission can rank two genotypes in the wrong order**.

*Checks of 2c and 2d within evolving populations* (`run_grid.py --design transmission`,
`analyze_transmission.py --persist`; 9 conditions x 10 runs, $N = 1000$, constant environment,
every individual of 40 cohorts per run followed for 100 generations).

1. **Class-level prediction (2c), nothing fitted.** Expected contribution after 100 generations
   of an individual one mismatch below the optimum, observed (95% CI) / predicted:

   | $\mu$ | clonal | crossover | free |
   |---|---|---|---|
   | 2 | 0.04 (0.02-0.06) / 0.14 | 0.56 (0.54-0.58) / 0.58 | 0.57 (0.56-0.59) / 0.58 |

   With recombination the prediction holds at every lag. An unfit individual keeps
   more than half the average long-term contribution, because recombination moves its genes
   into fit backgrounds. In clonal populations it is almost a dead end. There the class-only
   theory is right for short lags but about three times too high at long ones: the
   Markov assumption fails, as 2d expects. (Class-0 predictions are within 0.01 everywhere.)

2. **Fragility (2d).** Equally fit individuals of the same cohort: slope of contribution on the
   one-step prediction, observed / $A_k$ from the separately measured $\rho$.

   | $\mu$, recombination | $\rho$ | $k=5$ | $k=10$ | $k=20$ | $k=100$ |
   |---|---|---|---|---|---|
   | 0.5, none | 0.96 | 2.1 +- 1.3 / 3.8 | 6.4 +- 2.0 / 7.7 | 8.6 +- 4.5 / 13.5 | 17.8 +- 4.8 / 29.3 |
   | 0.5, crossover | 0.66 | 2.1 +- 2.2 / 2.4 | 2.1 +- 2.5 / 2.9 | 2.4 +- 2.6 / 3.0 | 2.4 +- 2.6 / 3.0 |
   | 0.5, free | 0.68 | 1.3 +- 1.6 / 2.5 | 2.8 +- 1.5 / 3.0 | 2.7 +- 1.7 / 3.1 | 2.6 +- 1.7 / 3.1 |
   | 2, none | 0.89 | 2.3 +- 0.5 / 3.4 | 4.0 +- 0.7 / 5.9 | 5.6 +- 0.9 / 8.0 | 9.0 +- 1.3 / 9.1 |
   | 2, crossover | 0.63 | 2.2 +- 0.8 / 2.3 | 2.7 +- 1.0 / 2.7 | 2.8 +- 1.1 / 2.7 | 2.8 +- 1.1 / 2.7 |
   | 2, free | 0.64 | 1.3 +- 0.5 / 2.3 | 1.9 +- 0.7 / 2.7 | 1.9 +- 0.8 / 2.7 | 2.0 +- 0.8 / 2.7 |

   The plateau with recombination and the growth without it are as predicted. The first-order
   formula is too high for clonal populations at intermediate lags, and at $\mu = 0.5$ also at
   $k = 100$. *[A single $\rho$ per generation is probably too simple there; not resolved.]*
   At $\mu = 0.05$ almost all offspring are neutral and neither $\rho$ nor the slope can be
   measured.

   In size: the most robust fifth of equally fit individuals leaves 0.46 +- 0.08 ($\mu = 0.5$)
   and 0.60 +- 0.12 ($\mu = 2$) more descendants per head than the most fragile fifth after 100
   clonal generations (average 1), but only 0.01-0.04 more with recombination.

*Check of the two-clone prediction* (`compete.py`, `compete_timecourse.py`). 150 optimal networks
from independent adaptation runs; $N = 1000$, $\mu = 0.5$, no recombination, 500 vs 500, 20
competitions per pair, predictions from separate runs of each network alone.
* 8 pairs in which one network has both higher one-generation transmission and fewer harmful
  mutations: it holds 98-100% after 100 generations (predicted 98-100%).
* 8 pairs in which the measures **conflict** (network M: higher one-generation transmission
  but more, milder harmful mutations). M falls below 50% in 7 of 8 pairs (one of them within
  error of 50%). Mean share of M, observed / predicted:

  | generation | 2 | 5 | 10 | 20 | 50 | 100 |
  |---|---|---|---|---|---|---|
  | | 0.502 / 0.504 | 0.503 / 0.508 | 0.488 / 0.490 | 0.420 / 0.416 | 0.233 / 0.243 | 0.159 / 0.159 |

*Data.* Deep mutational scans give $p_\text{worse}$ and the mean mutant fitness for pairs of
functional variants. 2d predicts that long competitions (mutator strains, RNA viruses) follow
$p_\text{worse}$, and short ones the mean mutant effect.

*Prediction* **P2.1:** for short lags, `lineage_slope` at lag $K$ $\approx (1-\beta_*^{K})/(1-\beta_*)$; for long lags use Result 2c,
with $\beta_c, \beta_r$ from the parent–offspring columns. This is a parameter-free check
of the theory against the simulations. It assumes a stationary environment and
approximately linear transmission.

### 3.3 Ideas 1 and 2 are one idea

For an individual with genotype $g$, its expected offspring fitness is, to first order in
$u$ and $r$,

$$
E[w_\text{offspring}\mid g] \approx (1-r)\big[(1-u)\,w(g) + u\,q(g)\big] + r\,\rho(g) ,
$$

where $\rho(g)$ is the expected fitness of recombinants of $g$ with random mates
(**recombinational neighbourhood quality**). So:
* **Idea 1** concerns the mutational part of fitness transmission, $q(g)$.
* **Idea 2** concerns the recombinational part, $\rho(g)$, together with the
  population-level consequence (Result 2b).

Both say that selection acts on how well a genotype transmits fitness, a second-order
trait, and not only on its fitness. *[conjecture, to derive]* With the mate pool held
fixed (mean field), recombination is again a linear operator. Result 1b then applies
with $K$ replaced by the recombination kernel, which predicts concentration on genotypes
with high $\rho$ (compare Azevedo et al. 2006: sex selects for robustness).

*Positioning.* Martin & Wagner (2009) showed that under recombination, Wagner-model
populations evolve "cis-regulatory complexes" that mitigate the deleterious effects of
recombination. That is the $\rho(g)$ part of 3.3 observed in simulation. Klug, Park &
Krug (2019) derived exact results on neutral "mesa" landscapes in which recombination
enhances robustness, through a per-genotype "recombination weight" that plays the role
of $\rho$. What is new here:
* the population-level consequence for fitness transmission and long-term fitness
  (Results 2a, 2b);
* a parameter-free test of it;
* the unification with idea 1.

### 3.4 Clustering of interacting genes

With one uniform crossover point among $n-1$ positions, genes $i$ and $j$ are separated
with probability $r_{ij} = |i-j|/(n-1)$. Under free recombination, $r_{ij} = 1/2$ for
every pair; without recombination, 0.

*[conjecture]* The recombination load from an epistatic pair is roughly
$\propto r_{ij}\times(\text{epistasis})\times(\text{linkage disequilibrium})$, so
selection should concentrate strong interactions between nearby genes. Classical
modifier theory (the reduction principle: Altenberg & Feldman 1987; Altenberg, Liberman & Feldman 2017) makes the
analogous prediction for recombination modifiers.

**P3.1:** `adj_ratio` > 1 only under crossover recombination. Free recombination and
no recombination are built-in controls (ratio 1).

## 4. Tests with real data

| prediction | what to measure | data (status) |
|---|---|---|
| Result 0: neutrality of regulatory mutations rises with sequence length or number of sites | fraction of single mutations with an expression effect, against promoter or enhancer length | Vaishnav et al. 2022 promoter model, all single mutants of native and random promoters (data public) |
| P1.1–P1.2: native sequences have better neighbourhoods than equal-expression random sequences | mean mutant expression-fitness $q$, native vs random sequences matched on expression | the same model; fitness is expression distance to the native level |
| P1.1 across $N_e\mu$: the effect is larger in species with larger $N_e\mu$ | $\Delta q$ in yeast vs fly vs human regulatory sequences | MPRA or deep mutational scans of enhancers and promoters in several species *(to collect)* |
| Result 2a/2b: transmission of fitness through recombination | slope of segregant fitness on parental fitness; additive vs epistatic variance; $\beta_r$ | yeast BY×RM: Bloom et al. 2013, 2015; Nguyen Ba et al. 2022 (public) |
| Result 2b: $\beta_*$ sets the long-term response | response to selection in sexual vs asexual populations | McDonald et al. 2016, experimental evolution with and without sex |
| P3.1: interacting genes cluster where crossovers would separate them | genomic distance and recombination rate between gene pairs with genetic interactions vs random pairs | yeast genetic interaction map (Costanzo et al. 2016 *(to verify)*), yeast recombination maps; precedent: essential and co-expressed genes cluster in low-recombination regions of yeast (Pál & Hurst 2003) |
| Result 2b in nature: fitness is heritable | additive genetic variance in fitness, which bounds $\beta$ | Bonnet et al. 2022: wild animal pedigrees, 19 populations |

## 5. Next steps

1. Exact checks with evonet's own map: for tiny systems ($n = 2$–3, $b = 3$, at most
   $2^{18}$ genotypes) compute $MW$ exactly and compare with simulations at large $N$.
2. Add columns: parent–offspring intercept and clonal slope $\beta_c$ (for $\ell$ and
   P2.1).
3. Finite-$N$ theory for the crossover between Results 1a and 1b.
4. Mean-field derivation of 3.3 for recombination.

## Verified references

* Kondrashov AS (1988) Deleterious mutations and the evolution of sexual reproduction.
  *Nature* 336:435–440. *[standard reference; not re-verified here]*

* Quasi-stationary distributions (Result 1c): Darroch & Seneta (1965) *J Appl Probab*
  2:88–100; review: van Doorn & Pollett (2013) *Eur J Oper Res* 230:1–14. *[standard
  results; not re-verified here]*

Checked against PubMed or publisher records (abstracts only for most):

* van Nimwegen, Crutchfield & Huynen 1999, PNAS. doi:10.1073/pnas.96.17.9716
* Azevedo et al. 2006, Nature. doi:10.1038/nature04488
* Ciliberti, Martin & Wagner 2007, PNAS. doi:10.1073/pnas.0705396104
* Vaishnav et al. 2022, Nature. doi:10.1038/s41586-022-04506-6
* Bloom et al. 2013, Nature. doi:10.1038/nature11867 ; Bloom et al. 2015, Nat Commun. doi:10.1038/ncomms9712
* Nguyen Ba et al. 2022, eLife. doi:10.7554/eLife.73983
* McDonald, Rice & Desai 2016, Nature. doi:10.1038/nature17143
* Chapel & de Boer 2026, Genome Biol Evol. doi:10.1093/gbe/evag196
* Papadadonakis, Kioukis, Karageorgiou & Pavlidis 2024, PeerJ. doi:10.7717/peerj.17918
* Smerlak 2021, J Theor Biol. doi:10.1016/j.jtbi.2021.110699
* Martin & Wagner 2009, Genetics. doi:10.1534/genetics.109.104174
* Forster, Adami & Wilke 2006, J Theor Biol. doi:10.1016/j.jtbi.2006.06.020
* Wilke et al. 2001, Nature. doi:10.1038/35085569
* Sella & Hirsh 2005, PNAS. doi:10.1073/pnas.0501865102
* Klug, Park & Krug 2019, PLoS Comput Biol. doi:10.1371/journal.pcbi.1006884
* Altenberg & Feldman 1987, Genetics. doi:10.1093/genetics/117.3.559 ; Altenberg, Liberman & Feldman 2017, PNAS. doi:10.1073/pnas.1619655114
* Frank 2012, J Evol Biol. doi:10.1111/j.1420-9101.2012.02498.x
* Huerta-Sanchez & Durrett 2007, Theor Popul Biol. doi:10.1016/j.tpb.2006.10.006
* Pál & Hurst 2003, Nat Genet. doi:10.1038/ng1111
* Bonnet et al. 2022, Science. doi:10.1126/science.abk0853
