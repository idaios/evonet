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

### 2.3 Predictions for idea 1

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
*Test:* estimate $T$ from population dumps (`-dump_freq`, parent indices), predict $c_K$
and compare with `lineage_slope`. *(to do)*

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
