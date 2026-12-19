# Idea 1: where evolving populations sit on fitness plateaus, and why

*Theory note for evonet (rewrite branch). Scope: the PI's idea 1 ("better neighbourhoods" among
genotypes of equal fitness). Idea 2 (fitness as an inherited trait) is treated separately in
`idea2_transmission.md`; connections are noted where they arise.*

**Status labels.** **[Theorem]**: proved here under the stated assumptions. **[Proposition]**:
proved, but relying on a standard limit theorem or a stated approximation whose error order is
given. **[Heuristic]**: an argument, not a proof. **[Checked]**: verified numerically; the script
is named (all in `theory/math/scripts/`, outputs in `theory/math/scripts/out/`).

---

## 0. The answer in plain language

1. **Fewer deleterious neighbours ("robustness") and milder deleterious neighbours are not equally
   important.** Two places with equal fitness differ in long-run growth by
   $\sigma \approx U\,\Delta(\text{neutral fraction})$ if one has *fewer* deleterious neighbours. That
   is first order in the genomic mutation rate $U$. If they have equally many deleterious neighbours but one
   set is *milder*, the difference is only $\sigma \approx U^2\,\Delta c/L$, second order (Theorem 4).
2. **A population can only "see" its neighbourhood if it carries mutants.** If $NU\to 0$ the
   population is at any equal-fitness genotype equally often, whatever the neighbourhood (Theorem 1).
   The preference switches on around $NU \sim 1$. In evonet's network it is at about 75% of its
   maximum by $NU = 1$ and saturates by $NU \approx 10$–$50$ (Sections 3.2 and 5).
3. **In evonet the infinite-population limit is extreme and can be computed without free parameters.**
   A random genotype on the optimum plateau has 95.6% neutral mutations. A genotype drawn from the
   infinite-population equilibrium has 99.2%, so its harmful-mutation rate is 5.5 times lower
   (Fleming–Viot computation, Corollary 3.4). The simulated populations reach 99.0% (grid, $N\mu\ge 50$). Their
   mean fitness, 0.99577, matches the prediction $e^{-U(1-0.992)} = 0.99601$ with nothing fitted.
4. **"More routes upward" is selected *against*, for two separate reasons.**
   (a) *Survivor conditioning* (Theorem 5): populations that are still on a plateau are the ones
   that have not found an exit. Their number of upward routes falls monotonically with time
   spent there, toward the quasi-stationary value. This holds at any $N$ and $U$.
   (b) *Robustness costs future routes* (Proposition 7): after an environmental shift, a genotype's
   new upward routes are a subset of its old deleterious mutations, $b_\text{new}(g) \le 1-\nu_\text{old}(g)$.
   Populations made robust before the shift therefore have about half the routes of random
   equal-fitness genotypes immediately after it. That is measured on evonet's own map: 0.0012–0.0015 against
   0.0021–0.0034.
5. **The draft's two-place competition (Result 1d) needs a finite-$N$ correction.** The mild place's
   clouds have a larger variance in reproductive value, which costs $(m_{2,A}-m_{2,B})/N$ per generation
   (Gillespie's variance effect). This cancels the mild place's head start at small $N$. It explains the
   referee's observation $P(A)=0.496$ at $N=100$, $u=0.01$ and the draft's unexplained
   shortfalls (Proposition 4.3).

---

## 1. The model as a stochastic process

### 1.1 Genotype, sites, mutation

A genotype is $g = (R_1[i], R_2[i])_{i=1..n}$, $2n$ regions of $B$ bits (`bits`); $L = 2nB$ binary
sites. In the experiments $n=10$, $B=10$, so $L=200$. A mutation (`mutate`) picks a gene and a region uniformly. With
probability $p_c$ (`p_ctrl`, default 0.01) it flips the control bit, otherwise one of the
$B-1$ binding bits. So site $j$ is flipped with probability
$$\kappa_j = \frac{1}{2n}\Big(p_c\,\mathbf 1[j\text{ control}] + \frac{1-p_c}{B-1}\mathbf 1[j\text{ binding}]\Big),\qquad \textstyle\sum_j\kappa_j = 1 .$$
The single-mutation kernel is $K(g,g\oplus e_j)=\kappa_j$, and it is **symmetric**: $K(g,g')=K(g',g)$.
Each offspring receives $\text{Poisson}(\mu)$ mutations, applied in sequence, with replacement. We write
$U:=\mu$ for the genomic mutation rate.

**Lemma 1 [Theorem].** The offspring kernel is $M = \sum_k e^{-U}\frac{U^k}{k!}K^k = \exp(U(K-I))$. It
equals independent flipping of every site $j$ with probability $p_j = \tfrac12(1-e^{-2U\kappa_j})$.
In particular $M$ is symmetric, entrywise positive, and positive definite.

*Proof.* The first equality is the Poisson mixture. Write $K=\sum_j\kappa_j X_j$, where $X_j$ flips site
$j$. The $X_j$ commute, so $\exp(U(K-I))=\prod_j\exp(U\kappa_j(X_j-I))$. Since $X_j^2=I$,
$\exp(a(X_j-I)) = e^{-a}(\cosh a\, I+\sinh a\, X_j) = (1-p)I + pX_j$ with $p = (1-e^{-2a})/2$.
Positive definiteness: the eigenvalues of $U(K-I)$ are real, so $\exp$ of them is positive. $\square$

*Consequence.* The draft's $M=(1-u)I+uK$ is the Bernoulli (at most one mutation) model. It agrees with
evonet only to first order in $U$; at order $U^2$ it misses $\tfrac{U^2}{2}K^2$ (see Corollary 3.2).

### 1.2 Development, phenotype, fitness

$W_{ij} = \pm\,\mathrm{popcount}((R_1[i]\gg 1)\,\&\,(R_2[j]\gg1))$ if $R_1[i]$'s control bit is
set, else 0. The sign is $+$ if $R_2[j]$'s control bit is set. The synchronous threshold map
$s_i(t+1)=\mathbf 1[\sum_j W_{ij}s_j(t)>0]$ is iterated from $s(0) = 1\cdots1$ to its attractor.
Let $d(g)$ be the number of key genes (here all 10) at which the attractor differs from the target.
For a cycle, `-cycle min` takes the cycle state with the largest $d$. Fitness is
$w(g)=f(d(g))$ with $f(d)=e^{-d^p/s}$; with $p=1$, $s=5$, $f(d)=e^{-d/5}$. So:

* fitness takes $n+1 = 11$ values. The **fitness class** $C_d=\{g: d(g)=d\}$ is the plateau;
* consecutive classes have the constant ratio $f(d+1)/f(d)=e^{-0.2}$, a per-class selection
  coefficient $s_1 = 1-e^{-0.2}=0.181$. Fitness is log-additive in $d$: there is **no epistasis at
  the phenotype level**. All epistasis comes from the genotype–phenotype map.

### 1.3 Reproduction (one generation, `reproduce`)

From the parent generation $(g_1,\dots,g_N)$, each of $N$ offspring independently:
1. picks parent $a$ with probability $w(g_a)/\sum_b w(g_b)$;
2. with probability $r$ picks a second parent $b$ the same way and inherits each gene (the
   pair $R_1[i],R_2[i]$) from $a$ or $b$. Under `free`, each gene independently with probability 1/2;
   under `crossover`, genes $<k$ from $a$ and the rest from $b$, with $k$ uniform on $\{1..n-1\}$;
3. receives the kernel $M$.

With `-shift T K`, $K$ distinct random genes of the target are flipped at generations
$t_0, t_0+T,\dots$, before parents are chosen. All genes are key genes in the experiments, so
"2 of 10", not "2 of 6" as the draft says in §2.4.

### 1.4 Observables (what the simulator measures)

For genotype $g$, with $\Delta(g') = d(g')-d(g)$ and weights $K$:

| symbol | definition | evonet column |
|---|---|---|
| $\nu(g)$ | $\sum_{g'}K(g,g')\mathbf 1[\Delta=0]$, neutral fraction | `neigh_neutral` |
| $b(g)$ | $\sum K\,\mathbf 1[\Delta<0]$, upward routes | `neigh_better` |
| $\delta(g)$ | $1-\nu-b$, deleterious fraction | `neigh_worse` |
| $\delta_k(g)$ | $\sum K\,\mathbf 1[\Delta = k]$, deleterious of severity $k$ | (`nwtool profile`: del1, del2) |
| $q(g)$ | $\sum K(g,g')w(g')$, mean single-mutant fitness | `neigh_mean_fitness` |
| $b^{(2)}(g)$ | $P(\text{two successive mutations reach }w>w(g))$ | `neigh2_better` |
| null | the same at the end of $L_w$ steps of chain $P$ below | `null_*` |

The **null walk** (`neutral_walk`) is the Markov chain $P(g,g')=K(g,g')$ for $g'\neq g$ with
$w(g')=w(g)$, and $P(g,g)=1-\nu(g)$. It is symmetric, so its stationary law is **uniform on the
connected neutral component** of $g$. We call this law $\mathrm{Unif}_S$.

### 1.5 Notation

| symbol | meaning |
|---|---|
| $N, U, r$ | population size, genomic mutation rate (`-mu`), recombination probability |
| $K, M$ | single-mutation kernel; offspring kernel $e^{U(K-I)}$ |
| $S$ | a plateau: a connected neutral set (or class $C_d$); $R$ = everything else |
| $W=\mathrm{diag}(w)$, $w_0$ | fitness matrix; fitness on $S$ |
| $K_{SS},K_{SR},\dots$ | blocks of $K$ |
| $\mu_1(\cdot)$ | largest eigenvalue |
| $\nu,b,\delta,q$ | neighbourhood statistics (1.4) |
| $\kappa$ | $N\pi_\text{fix}(s_1)$: beneficial fixation probability relative to a neutral one; $\approx 0.33N$ in evonet |
| $\tau_f$ | $\sum_{t\ge0}\rho_f(t)$, integrated autocorrelation time of $f(X_t)$ under the null walk (proposal units) |
| $\Phi$ | $\mathrm{diag}\big(w_h/(w_0-w_h)\big)_{h\in R}$ |
| $\lambda$ | Perron root of $MW$ (asymptotic growth rate) |

*Simplifications used below, and their cost.*
1. Most theorems use a generic finite landscape with symmetric $K$, not evonet's map. They hold for
   evonet exactly, but their inputs (eigenvectors, spectra) must be computed numerically for the map.
2. The weak-mutation results use the SSWM limit $NU\to0$. They fail at the $NU$ of most experiments,
   so they are paired with the infinite-population theory and simulation.
3. Recombination is treated only qualitatively (Section 3.8); there is no theorem for $r>0$.

---

## 2. Definitions: what "better neighbourhood" means

Fix a plateau $S$, all genotypes with fitness $w_0$. For $g\in S$, the **neighbourhood profile** is the
law of $\Delta$ under $K(g,\cdot)$, i.e. the vector $(b(g), \nu(g), \delta_1(g),\delta_2(g),\dots)$.

**Definition 2.1 (static orderings).** For $g,g'\in S$:
* (O1) *dominance*: the mutant fitness law of $g$ stochastically dominates that of $g'$
  (first order). This is the strongest sense of "better neighbourhood".
* (O2) *robustness*: $\delta(g)\le\delta(g')$ (fewer deleterious neighbours).
* (O3) *mildness*: $\delta(g)=\delta(g')$ and, conditional on being deleterious, the severities
  of $g$'s mutants are stochastically smaller.
* (O4) *mean quality*: $q(g)\ge q(g')$ (`neigh_mean_fitness`).
* (O5) *evolvability*: $b(g)\ge b(g')$; (O5$_k$) the same for $k$-step routes.

These are the PI's examples: "milder or fewer deleterious neighbours" = (O2)/(O3), "more routes
upward" = (O5). (O1) implies (O4); (O2) and (O3) are both special cases of (O1) when $b=0$.

**Definition 2.2 (dynamical orderings).** These say how *selection* ranks places.
* (D1) *growth rate*: for a place $S_X$ (a set of equal-fitness genotypes separated from the rest of $S$),
  $\lambda_X$ is the Perron root of $MW$ restricted to $S_X$ and everything mutationally reachable from it
  except other places. $X$ is better than $Y$ if $\lambda_X>\lambda_Y$.
* (D2) *return mass*: $h(g)$ of Theorem 3, the expected discounted number of descendants of an
  offspring of $g$ that are back on the plateau.

**Lemma 2.3 [Theorem] (monotonicity).** If the landscape around place $X$ is the image of the one
around $Y$ under a $K$-preserving bijection that does not lower any fitness, then $\lambda_X\ge\lambda_Y$,
strictly if some fitness is raised. In particular, (O1) holding for every genotype of the local
landscape implies (D1).
*Proof.* $W^{1/2}MW^{1/2}$ is entrywise increasing in $w$, and its Perron root is strictly increasing
in every entry, since the matrix is positive (Perron–Frobenius). $\square$

The static orderings are properties of one genotype. Selection acts on (D1)/(D2), which are properties
of a whole region, weighted by how long lineages stay there. The rest of this note is about the
relation between the two.

---

## 3. Results

### 3.1 Weak mutation: no neighbourhood preference

**Theorem 1 [Proposition; exact for Moran].** Fix $N$ and let $U\to0$, with time measured in
units of $1/U$ generations. The population is monomorphic except for a fraction $O(NU\log N)$ of the
time. Its resident genotype converges to the Markov chain with rates
$q(g\to g') = N\,K(g,g')\,\pi_N(w(g')/w(g))$, where $\pi_N(\cdot)$ is the fixation probability of one
mutant of relative fitness $w'/w$. If $\pi_N(\rho)/\pi_N(1/\rho)=\rho^{c}$ for all $\rho$
(Moran: exactly, with $c = N-1$; Wright–Fisher in Kimura's diffusion: approximately, with $c=2(N-1)$), the chain is
reversible with stationary law
$$\pi(g)\propto w(g)^{c}.$$
Given its fitness, the resident is therefore **uniform over the fitness class**. It is independent of
$\nu,b,\delta,q$ or any other neighbourhood property.

*Proof.* Convergence to the trait-substitution chain for fixed $N$: each mutant lineage is absorbed in a
time with finite mean, which is $o(1/U)$. A standard argument (e.g. Champagnat 2006, for the
Moran model) gives the limit. For reversibility, detailed balance
$\pi(g)q(g\to g')=\pi(g')q(g'\to g)$ reduces to $w(g)^c\pi_N(w'/w) = w(g')^c\pi_N(w/w')$, using
$K(g,g')=K(g',g)$. For Moran, $\pi_N(\rho) = (1-\rho^{-1})/(1-\rho^{-N})$, and the ratio is $\rho^{N-1}$. $\square$

*Remarks.*
1. Without exact power-law fixation (exact Wright–Fisher), the chain can be non-reversible only
   through cycles that visit three or more fitness classes. A cycle within one class plus one
   neighbour class has ratio $R(\rho)R(1/\rho)=1$. The resulting non-uniformity within a class is
   second order in the small deviation of $\ln R$ from $c\ln\rho$, and is negligible here.
2. Uniformity is over the whole class. Uniformity over the *connected neutral component*,
   which the null walk samples, is what one sees on times shorter than valley crossings.
3. **This is the draft's Result 1a, which I confirm**, with these additions:
   it is a limit statement (Proposition 3.1 gives the first correction), and the relevant clock is
   $tU$ (Proposition 3.2).

**Proposition 3.1 [Heuristic, first order in $NU$] (robustness tilt).** For small $NU$, the leading
correction to Theorem 1 on a plateau $S$ is the tilt
$$\pi(g)\propto \exp\{-2(N-1)\,U\,\delta(g)\}\quad\Rightarrow\quad E_\pi[\nu]-\overline\nu_S = 2(N-1)U\,\mathrm{Var}_S(\nu)+O((NU)^2).$$
*Argument.* A resident clone $g$ at mutation–selection balance grows at rate $w_0e^{-U\delta(g)}$
(Haldane–Muller; Lemma 1 with first-order expansion). A neutral mutant $g'$ therefore has effective
selection coefficient $U(\delta(g)-\delta(g'))$. Kimura's $\pi\approx \frac1N(1+(N-1)s)$ gives forward/backward
rate ratio $e^{2(N-1)U(\delta(g)-\delta(g'))}$, i.e. detailed balance with the stated tilt. Validity needs
$NU\ll1$ *and* $N s_1\gg1$, so that deleterious mutants are purged before the neutral mutant's fate is decided.
*[Checked; `check_finiteN.py`, toy landscape on $\{0,1\}^{12}$, $N=100$.]* For $NU\le0.3$ the simulated
$E[\nu]$ is consistent with the tilt (0.6009 ± 0.006 against 0.6018 at $NU=0.3$), but the precision cannot
separate it from uniform. **For $NU\ge1$ the tilt overshoots badly** (0.70 against the simulated 0.615 at $NU=3$).
The exponential tilt holds only while the population is effectively monomorphic at the neutral level.
Beyond that, the infinite-population limit of Theorem 3 takes over.

**Proposition 3.2 [Theorem, SSWM; Heuristic beyond] (the clock is $tU$).** In the SSWM limit the
resident on a plateau performs the null walk $P$ of Section 1.4, at rate $U$ proposals per generation.
So relaxation to any stationary placement takes about $\tau/U$ generations, where $\tau$ is the
mixing time of $P$ in proposals.
*Proof.* Neutral substitutions occur at rate $NUK(g,g')\cdot\frac1N = UK(g,g')$. A proposal to a
non-neutral genotype is rejected (it does not fix, or fixes with probability $O(e^{-2Ns_1})$). This
is $P$ run in continuous time at rate $U$. $\square$

*[Checked, evonet map.]* `nwtool walk` gives $\tau_\nu \approx 750$–$1350$ proposals on the optimum
plateau, for 10 independent starting genotypes (`out/walk_autocorr.out`). **Consequence:** in 5000
generations at $\mu=0.005$, a lineage experiences only 25 mutations, about $\tau/40$. The grid's low-$\mu$ cells
measure where populations *arrived* (Proposition 6), not where they would settle. Indeed
$\nu_\text{pop}-\nu_\text{null}=-0.009$ at generation 5000 for $N=1000$, $\mu=0.005$, right after the
populations reached the optimum.

### 3.2 Infinite population: the exact effective neighbourhood

Let $S$ be the set of genotypes of maximal fitness $w_0$ (or the plateau with fitter genotypes
removed; see Theorem 5 for when they are present). Let $x$ be the equilibrium of $x\mapsto MWx/\|MWx\|_1$,
i.e. the Perron vector of $MW$, and $x_S$ its restriction to $S$, normalised.

**Theorem 3 [Theorem] (effective kernel).** Let $\lambda=\mu_1(MW)$. Then
$\lambda > \mu_1(W_R^{1/2}M_{RR}W_R^{1/2})$, and $x_S$ is the Perron vector of the *symmetric*, entrywise
positive matrix
$$H(\lambda) = M_{SS} + M_{SR}W_R^{1/2}\big(\lambda I - W_R^{1/2}M_{RR}W_R^{1/2}\big)^{-1}W_R^{1/2}M_{RS},$$
with eigenvalue $\lambda/w_0$. With $h(g)=\sum_{g'\in S}H_{gg'}$,
$$E_{x_S}[h] = \frac{\lambda}{w_0} = \frac{\bar w}{w_0}\ \ \ge\ \ \frac{1}{|S|}\sum_{g\in S}h(g),$$
with equality iff $h$ is constant on $S$.

*Proof.* $MW$ is entrywise positive (Lemma 1), so $\lambda$ is simple. The Perron root of a principal
submatrix of a positive matrix is strictly smaller. $MW$ is similar to $W^{1/2}MW^{1/2}$, so the same
holds for the symmetric $R$-block. Write $\lambda x=MWx$ in blocks and eliminate $x_R$:
$\lambda x_S = w_0[M_{SS} + M_{SR}W_R(\lambda-M_{RR}W_R)^{-1}M_{RS}]x_S$. The identity
$W_R(\lambda - M_{RR}W_R)^{-1} = W_R^{1/2}(\lambda - W_R^{1/2}M_{RR}W_R^{1/2})^{-1}W_R^{1/2}$ gives $H$.
$H$ is symmetric, so $x_S$ is also its left eigenvector. Then $h^\top x_S = \mathbf 1^\top Hx_S = (\lambda/w_0)\mathbf 1^\top x_S$.
$\bar w=\lambda$ because $\mathbf 1^\top M=\mathbf 1^\top$. The inequality is Rayleigh's principle with
test vector $\mathbf 1$. $\square$

*Plain language.* Expanding the resolvent as a series over generations:
$H_{gg'}$ counts the ways an offspring of $g$ either lands directly on $g'\in S$, or leaves the
plateau and has descendants that return to $g'$, each generation off the plateau weighted by
fitness and discounted by $\lambda$. $h(g)$ is the plateau-return value of $g$'s offspring: the PI's
"neighbourhood quality" made exact. It increases with the number of neutral neighbours
(direct returns) and with the mildness of deleterious neighbours (long excursions that come back).
The infinite population sits where $h$ is large, and its mean fitness relative to $w_0$ equals the
population average of $h$.

**Corollary 3.1 (order $U^0$: van Nimwegen et al. 1999).** As $U\to0$, $x_S\to$ the Perron vector
of $K_{SS}$, and $E_{x_S}[\nu] = \mu_1(K_{SS}) \ge \overline{\nu}_S$. Writing $K_{SS}=P-\mathrm{diag}(1-\nu)$
shows that **this limit is the quasi-stationary law of the null walk killed at every non-neutral
proposal.** The infinite population is uniform on $S$ *conditioned on its ancestral lineage never
having proposed a non-neutral mutation*.

**Corollary 3.2 [Theorem] (order $U$, Poisson mutation).** If $K_{SS}$ has a simple top eigenvalue, then
$$x_S = \mathrm{Perron}\Big(K_{SS} + U\,K_{SR}\big(\Phi+\tfrac12 I\big)K_{RS}\Big) + O(U^2),\qquad \Phi=\mathrm{diag}\Big(\frac{w_h}{w_0-w_h}\Big).$$
Each deleterious neighbour $h$ contributes weight $\phi(h)+\tfrac12 = \frac{w_0+w_h}{2(w_0-w_h)}$.
*Proof.* $M = e^{-U}[I+UK+\tfrac{U^2}{2}K^2+O(U^3)]$ and $(K^2)_{SS}=K_{SS}^2+K_{SR}K_{RS}$. In
$H$, the resolvent is $\mathrm{diag}(1/(w_0-w_h))+O(U)$, and $M_{SR}=UK_{SR}+O(U^2)$. Collecting terms gives
$H = e^{-U}[I + U(K_{SS} + \tfrac U2K_{SS}^2 + UK_{SR}(\Phi+\tfrac12)K_{RS})] + O(U^3)$. Adding
$\tfrac U2K_{SS}^2$ does not change the eigenvectors of $K_{SS}$, and the first-order eigenvector perturbation
follows. The $O(U^2)$ constant scales as $1/\mathrm{gap}(K_{SS})^2$. $\square$

**Disagreement with the draft (Result 1b).** The draft's $A(u)=K_{SS}+uK_{SR}\Phi K_{RS}$ is right for
Bernoulli mutation. Under evonet's Poisson mutation it has an $O(U)$ error, not $O(U^2)$. The extra
$\tfrac12$ is two mutations in one offspring that pass through $h$ without $h$ ever being selected.
Even lethal neighbours ($w_h=0$) keep weight $\tfrac12$. *[Checked: `check_qs_exact.py`.]* On a random
landscape on $\{0,1\}^{10}$, halving $U$ divides the draft's error by 2.60, 2.31, 2.11, 2.01 (→ 2, order $U$).
It divides the corrected error by 3.19, 3.48, 3.71, 3.85 (→ 4, order $U^2$). Theorem 3's identities hold to
$10^{-14}$, and $\exp(U(K-I))$ equals the independent-site kernel to $10^{-16}$.

**Corollary 3.3 (weak heterogeneity).** If the variation of $\nu$ on $S$ is small compared with the
spectral gap of $P$, then
$$E_{x_S}[\nu]-\overline\nu_S = \sum_{t\ge0}\mathrm{Cov}_{\mathrm{Unif}_S}\big(\nu(X_0),\nu(X_t)\big) + O(\|\tilde\nu\|^3) = \mathrm{Var}_S(\nu)\,\tau_\nu + \dots$$
(second-order Rayleigh–Schrödinger for $\mu_1(P-\mathrm{diag}(1-\nu))$, using $(I-P)^+=\sum_{t\ge0}P^t$ on mean-zero vectors).

**Corollary 3.4 [Checked] (evonet is far outside the perturbative regime).** On evonet's optimum
plateau, $\overline\nu = 0.956$, $\mathrm{sd}(\nu)\approx 0.07$ and $\tau_\nu\approx 10^3$. So
$\mathrm{Var}(\nu)\tau_\nu\approx 4$–$7$, while the largest possible effect is $1-\overline\nu=0.044$.
Corollary 3.3 and the draft's expansion are meaningless here: the Perron vector is **localised** in
the most robust parts of the plateau. Its value has to be computed. I did this with a Fleming–Viot
particle system on evonet's own map (`nwtool fv`): $M$ walkers follow the null walk, and a walker that
proposes a non-neutral mutation is replaced by a copy of a random other walker. Its stationary law
converges to the quasi-stationary law of Corollary 3.1 as $M\to\infty$ (finite state space; Asselah,
Ferrari & Groisman 2011). Result: three runs, $M=1000, 1000, 250$, 40 000 rounds, independent
starting genotypes.

| | $\nu$ | $\delta_1$ | $\delta_{\ge2}$ | $q$ | killed per round $=1-\mu_1$ |
|---|---|---|---|---|---|
| uniform on plateau (null walks) | 0.956 | 0.020 | 0.024 | 0.982 | – |
| Perron limit (FV), all runs | **0.992** | 0.0068 | 0.0011 | 0.998 | 0.0080 |
| evolved, $N=1000$, $\mu=0.5$, clonal (transmission runs, $d=0$ individuals) | 0.992 | 0.0072 | 0.0008 | 0.998 | – |

The limit is reached within 1000 rounds and does not depend on $M$. Two features:
* the robust region is depleted **22-fold** in severe mutations ($\delta_{\ge2}$) and only 3-fold in
  single-class ones ($\delta_1$). The mildness preference (O3) shows up in the *shape* of the profile;
* mean fitness. Theorem 3 gives $\bar w/w_0 = \lambda \approx e^{-U(1-\mu_1)}$ to first order. For $U=0.5$:
  $e^{-0.004} = 0.99601$. The grid ($N=1000$, $\mu=0.5$, clonal, generations ≥ 2000) gives
  **0.99577**. A uniform placement would give $e^{-0.5\times0.044}=0.978$.

### 3.3 Two places of equal fitness: how strong is the preference?

Let $A$, $B$ be places (Definition 2.2) with Perron data $(\mu_X, y_X)$ of $K_{S_XS_X}$, where $y_X$ is unit-norm.

**Theorem 4 [Theorem] (hierarchy).** For fixed landscapes and $U\to0$,
$$\frac{\lambda_X}{w_0} = e^{-U}\Big[1 + U\mu_X + U^2\Big(\tfrac{\mu_X^2}{2} + c_X\Big)\Big] + O(U^3),\qquad c_X = \big\langle y_X,\,K_{SR}(\Phi+\tfrac12 I)K_{RS}\,y_X\big\rangle .$$
Hence $\sigma_{AB}:=\ln(\lambda_A/\lambda_B) = U(\mu_A-\mu_B) + O(U^2)$. When $\mu_A=\mu_B$,
$\sigma_{AB} = U^2(c_A-c_B)+O(U^3)$.
*Proof.* First-order perturbation of the top eigenvalue of the matrix in the proof of Corollary 3.2. $\square$

*Plain language.* Having **fewer** deleterious neighbours (robustness, (O2); more precisely a larger
spectral neutrality $\mu_X$) is worth $U\times$(difference). Having equally many but **milder**
ones (O3) is worth only $U^2\times$(difference in $c$). For a single-genotype place with $L$ equally likely
mutations, each to fitness $w_0(1-s_X)$, $c_X = \frac1L\big(\frac{1-s_X}{s_X}+\frac12\big)$. This gives the
draft's $\sigma=\frac{U^2}{L}[\frac{1-s_A}{s_A}-\frac{1-s_B}{s_B}]$. The $\tfrac12$ cancels between the places,
so the draft's value is correct.

**Proposition 4.2 [Theorem] (exact reproductive-value martingale).** In the finite Wright–Fisher
population, let $v^X$ be the left Perron vector of $MW$ on place $X$ (reproductive value per
individual), and $Z_X(t)=\sum_{i\in X}v^X(g_i(t))$. Then exactly
$E[Z_X(t+1)\mid\mathcal F_t] = \lambda_X Z_X(t)/\bar w(t)$.
*Proof.* $E[Z_X'\mid\mathcal F]=N\sum_{i\in X}\frac{w_i}{N\bar w}\sum_j M_{ji}v_j = \frac1{\bar w}\sum_{i\in X}(W M^\top v)_i = \frac{\lambda_X}{\bar w}\sum_{i\in X}v_i$. $\square$

**Proposition 4.3 [Heuristic diffusion; Checked].** Normalise $\sum_jx^X_jv^X_j=1$ and let
$m_{2,X}=\sum_jx^X_j(v^X_j)^2$. This is the mean squared reproductive value of an offspring in a cloud
at equilibrium; $m_2-1$ is its variance. The RV-weighted frequency $P=Z_A/(Z_A+Z_B)$ then has, to leading order,
$$\text{drift } \Big[\sigma_{AB}-\frac{m_{2,A}-m_{2,B}}{N}\Big]P(1-P),\qquad \text{variance } \frac{P(1-P)\,[(1-P)m_{2,A}+Pm_{2,B}]}{N}.$$
Starting from $N/2$ copies of each peak, $P_0=v^A(\text{peak})/(v^A(\text{peak})+v^B(\text{peak}))$. Then
$$P(A\text{ wins})=\frac{\int_0^{P_0}D(p)^{\gamma}dp}{\int_0^1D(p)^{\gamma}dp},\quad D(p)=(1-p)m_{2,A}+pm_{2,B},\ \gamma=\frac{2N\sigma_{AB}}{m_{2,A}-m_{2,B}}-2 .$$
*Derivation.* The variance comes from the multinomial sampling of $N$ offspring. The extra drift term is the delta-method bias of the
ratio $Z_A/(Z_A+Z_B)$. With $Y$ the offspring RV, $E[P']-P \approx -\mathrm{Cov}(X,S)/E[S]^2+E[X]\mathrm{Var}(S)/E[S]^3 = -P(1-P)(m_{2,A}-m_{2,B})/N$.
It is Gillespie's (1974) "variance in offspring number" effect, applied to places. It is $O(1/N)$ per generation
but acts for $O(N)$ generations, so it changes fixation probabilities by $O(1)$.

*Plain language.* A place with mild neighbours accumulates many low-value mutants. That gives it a
transient head start ($P_0>\tfrac12$), but also a noisier reproductive value, which is a selective
cost of order $1/N$. At $N=100$, $U=0.01$ the two cancel almost exactly, and the mild place wins only half the time.
This answers the referee's point (2).

*[Checked: `check_twoplace_rv.py` with the draft's `toy_twoplace.c`, $L=20$, $s_A=0.05$, $s_B=0.5$, clonal, 3000 replicates per row; `out/twoplace_rv.out`.]*

| $N$ | $u$ | fitness | $N\sigma$ | $P_0$ | $m_{2A}$ | naive $1/(1{+}e^{-N\sigma})$ | Prop. 4.3 | simulated (95% CI) |
|---|---|---|---|---|---|---|---|---|
| 100 | 0.01 | epistatic | 0.009 | 0.540 | 1.20 | 0.502 | **0.502** | 0.496 (0.478–0.514) |
| 300 | 0.01 | epistatic | 0.027 | 0.540 | 1.20 | 0.507 | **0.507** | 0.505 (0.487–0.523) |
| 100 | 0.05 | epistatic | 0.215 | 0.635 | 1.85 | 0.554 | **0.547** | 0.560 (0.543–0.578) |
| 300 | 0.05 | epistatic | 0.65 | 0.635 | 1.85 | 0.656 | **0.619** | 0.617 (0.600–0.635) |
| 300 | 0.10 | epistatic | 2.3 | 0.677 | 2.26 | 0.910 | **0.822** | 0.820 (0.806–0.833) |
| 100 | 0.10 | epistatic | 0.77 | 0.677 | 2.26 | 0.683 | 0.640 | 0.680 (0.663–0.696) |
| 100 | 0.20 | epistatic | 2.3 | 0.685 | 2.46 | 0.912 | 0.819 | 0.856 (0.844–0.869) |
| 300 | 0.10 | multiplicative | 2.7 | 0.818 | 4.64 | 0.935 | 0.767 | 0.793 (0.779–0.807) |
| 100 | 0.10 | multiplicative | 0.89 | 0.818 | 4.64 | 0.709 | 0.621 | 0.698 (0.681–0.714) |
| 100 | 0.20 | multiplicative | 3.5 | 0.920 | 9.65 | 0.970 | 0.781 | 0.945 (0.936–0.953) |

The formula is accurate (within the CI) when $m_{2,A}\lesssim2.3$ and $N\ge300$. It is too
pessimistic for very spread clouds at $N=100$ (last four rows). There the mild cloud is far from
its deterministic shape: only $N x_0\approx 20$ individuals sit at the peak, so $m_2$ computed from
the deterministic cloud overstates the noise. Without the Gillespie term (taking $P_0$ alone) the predictions are
worse everywhere (column `RV0` of the output: 0.54 instead of 0.50 in row 1). **Status:** the leading-order
drift and the head start are derived. A finite-$N$ cloud theory for $Nx_0 = O(10)$ is open.

*Disagreement with the draft.* Result 1d explains the shortfall of clonal simulations by background selection lowering
$N_e$. That is part of it ($m_2>1$ inflates the variance), but the missing drift
$-(m_{2,A}-m_{2,B})/N$ is the larger term at small $N\sigma$. The draft also starts from pure peaks without
accounting for $P_0\ne\tfrac12$.

### 3.4 Plateaus with exits: why survivors have fewer routes upward

Weak mutation (SSWM) on a plateau $S$ with upward exits. Time is in units of $1/U$ generations. Neutral
substitutions occur at rate $K(g,g')$, giving generator $A = P-I$ on $S$. Upward substitutions occur at rate $\kappa\,K(g,g')$
with $\kappa=N\pi_\text{fix}(s_1)$; this "kills" the plateau process. Deleterious substitutions,
$O(e^{-2Ns_1})$, are ignored. Write $\varepsilon=\kappa$ and $Q=A-\varepsilon\,\mathrm{diag}(b)$.
(For evonet, $1+s=e^{0.2}$, and the WF fixation probability of a single mutant is $\approx0.33$, so $\kappa\approx0.33N$:
330 for $N=1000$. The draft's "$\approx 2Ns$" uses a small-$s$ formula that does not apply here.)

**Theorem 5 [Theorem].** Let $\nu_\text{QSD}$ be the quasi-stationary law (normalised Perron vector of
the symmetric matrix $Q$), and let $\mu_t$ be the law at time $t$ of populations that started uniform on $S$
and are still on it.
1. (draft's Result 1c) $E_{\nu_\text{QSD}}[b] = -\mu_1(Q)/\varepsilon \le \bar b_S$, with equality iff $b$ is constant.
2. **Monotonicity:** $t\mapsto E_{\mu_t}[b]$ is non-increasing, from $\bar b_S$ to $E_{\nu_\text{QSD}}[b]$. The exit
   hazard $\varepsilon E_{\mu_t}[b]$ is therefore decreasing: plateau-leaving times have a decreasing failure rate.
3. **Initial slope ("Fisher's theorem of escape"):** $\frac{d}{dt}E_{\mu_t}[b]\big|_{t=0} = -\varepsilon\,\mathrm{Var}_S(b)$.
4. **Weak selection:** $E_{\nu_\text{QSD}}[b] = \bar b_S - \varepsilon\sum_{t}\!{}^{*}\,C_b(t) + O(\varepsilon^2)$, where
   $\sum^*C_b = \langle\tilde b,(-A)^+\tilde b\rangle/|S| = \int_0^\infty\mathrm{Cov}_{\mathrm{Unif}_S}(b(X_0),b(X_t))\,dt$.
5. **Strong selection:** with $B=\{g\in S: b(g)=0\}$ and $\lambda_D(B)$ the top eigenvalue of $A$
   restricted to $B$ (killed on leaving $B$), $E_{\nu_\text{QSD}}[b]\le -\lambda_D(B)/\varepsilon$.

*Proof.* (1) $Q$ is symmetric and $\mathbf 1^\top A=0$, so $\mathbf 1^\top Q\nu=-\varepsilon b^\top\nu$; Rayleigh with $\mathbf 1$.
(2) $\mu_t\propto\mathbf 1^\top e^{tQ}$. Let $F(t)=\mathbf 1^\top e^{tQ}\mathbf 1=\sum_k\langle\mathbf 1,\phi_k\rangle^2e^{\lambda_kt}$.
Then $F'(t)=\mathbf 1^\top e^{tQ}Q\mathbf 1=-\varepsilon\,\mathbf 1^\top e^{tQ}b$, so
$E_{\mu_t}[b]=-F'(t)/(\varepsilon F(t))$. A positive mixture of exponentials is log-convex (Cauchy–Schwarz),
so $F'/F$ is non-decreasing. (3) Differentiate at 0, using $Q\mathbf 1=-\varepsilon b$:
$\frac{d}{dt}(-F'/\varepsilon F)=-\frac1\varepsilon\big(\frac{F''}{F}-\frac{F'^2}{F^2}\big)=-\varepsilon(\overline{b^2}-\bar b^2)$.
(4) Second-order perturbation of the simple eigenvalue 0 of $A$ (connected $S$):
$\mu_1(Q)=-\varepsilon\bar b+\varepsilon^2\langle\tilde b,(-A)^+\tilde b\rangle/|S|+O(\varepsilon^3)$; combine with (1).
(5) Restricting the Rayleigh quotient of $Q$ to vectors supported on $B$, where $b=0$, gives $\mu_1(Q)\ge\lambda_D(B)$. $\square$

*[Checked: `check_qsd_theory.py`, random three-level landscape on $\{0,1\}^{11}$, $|S|=1425$.]* Identity (1)
holds to all digits. The error of (4) scales as $\varepsilon^2$ (5.3e-9 → 2.1e-8 → 8.4e-8 → 3.4e-7 as $\varepsilon$
doubles). (5) is nearly tight at $\varepsilon=100$ (0.00497 against the bound 0.00521). (2) is monotone on a log grid
$t\in[10^{-4},10^3]$. The numerical slope at 0 is −0.1057, against $-\varepsilon\mathrm{Var}(b)=-0.1057$.

*Plain language.* Every population on the plateau is at risk of leaving through an upward route.
Those still present are, increasingly, those sitting where routes are rare. The fall in
average routes starts at a rate equal to the variance of routes across the plateau (like Fisher's
theorem, with "leaving" in place of "dying"). It stops at the quasi-stationary value. In evonet
$\kappa\approx 330$ ($N=1000$) is far beyond the mixing rate, so regime (5) applies: survivors sit in
route-free pockets, and their mean $b$ is set by how fast neutral drift carries them out of those pockets,
divided by $\kappa$.

*Beyond SSWM [Heuristic].* For $NU\gtrsim1$ the population is a cloud. Its exit rate is roughly
$\kappa U\,\bar b_\text{cloud}$, and the same conditioning applies to the cloud's centre. Statements 1–3
carry over if the cloud's motion is (approximately) reversible with uniform stationary law. By
Theorem 3 it is not: at large $NU$ the cloud also prefers robust regions. Both forces act together.

### 3.5 Entry points and mutant carriers: size-biasing

**Proposition 6 [Theorem].** Let parents be distributed as $\mu$ on a class $C$, and let $h$ be a random
mutant conditioned to fall in class $C'\neq C$. Then $h$ has law $\propto(K\mu)(h)\mathbf 1_{C'}(h)$. If $\mu$ is
uniform on $C$, this is the uniform law on $C'$ **size-biased by $k(h):=K(h,C)$**, the number of $h$'s
neighbours in $C$. Consequently
$$E[k(h)]=\frac{E_{C'}[k^2]}{E_{C'}[k]}\ \ge\ E_{C'}[k],\qquad E[\nu(h)]-\overline\nu_{C'}=\frac{\mathrm{Cov}_{C'}(\nu,k)}{E_{C'}[k]} .$$
*Proof.* $P(h)\propto\sum_{g\in C}\mu(g)K(g,h)$. For uniform $\mu$ this is $\propto K(h,C)$ by symmetry. Cauchy–Schwarz. $\square$

Two applications:
* **Carriers** ($C'$ one class below the plateau $C$). A freshly mutated individual has at least as many
  routes back up to $C$ as a random genotype of its own class. In `neigh_better` this is a positive
  population − null bias, proportional to the fraction of carriers, roughly $U\delta/s_1$ in a clonal
  population. It is largest at high $U$ (grid, $N=100$, $\mu=0.5$, shifting: $b$ 0.011 against 0.0039).
* **Entry points** ($C'$ one class above). A population that has just moved up arrives at a genotype
  with at least as many downward neighbours as a random genotype of the new plateau. Since $\nu+k\le1$, the covariance
  is typically negative, i.e. arrivals are *fragile*. This explains negative $\Delta\nu$ right after
  arrival (grid $N=1000$, $\mu=0.005$, clonal, constant: $\Delta\nu=-0.009$ at generation 5000, just after the optimum was reached;
  shifting clonal cells: $\nu_\text{pop}<\nu_\text{null}$). The bias decays on the time scale $\tau/U$ (Proposition 3.2).

### 3.6 After an environmental shift

Consider a genotype with a fixed-point attractor at the old optimum ($d=0$). A mutation changes the attractor by flipping
a set $F$ of genes, so it is deleterious before the shift with severity $|F|$. After flipping the target at $J$, its new effect is
$\Delta d_\text{new}=|F|-2|F\cap J|$.

**Proposition 7 [Theorem for fixed-point genotypes].** Let $\kappa_F(g)$ be the weight of mutations
that flip exactly $F$. Then
$$b_\text{new}(g)=\sum_{F:\,|F\cap J|>|F|/2}\kappa_F(g)\ \le\ \delta_\text{old}(g)=1-\nu_\text{old}(g),$$
and for $J$ a uniform random pair out of $n=10$, $E_J[b_\text{new}]=\tfrac{2}{n}\kappa_1+\tfrac1{45}\kappa_2+\tfrac{3}{45}\kappa_3+\dots$,
with $\kappa_k=\sum_{|F|=k}\kappa_F$.
*Proof.* $|(\text{old target}\oplus F)\oplus J|$ counted over key genes; $P(|F\cap J|>|F|/2)$ under random $J$. $\square$

*Plain language.* **The routes that open after a shift are a subset of the mutations that were harmful
before it.** Selection for robustness (Theorem 3, first order in $U$) removes exactly the material
from which new routes are made. Selection for mildness (second order) keeps single-gene mutations
($\kappa_1$), which give most new routes. In evonet the first effect dominates.

*[Checked: `shift_experiment.py`, evonet map, 200 optimal genotypes per condition from the constant-
environment runs, 5 random pairs $J$, `out/shift.out`.]* Immediately after the shift (all genotypes at $d=2$):

| evolved in | $b_\text{new}$, population | null A: uniform on old plateau, then shift | null B: evonet's null (walk on new plateau) |
|---|---|---|---|
| $\mu=0.05$, clonal | 0.0019 | 0.0034 | 0.0052 |
| $\mu=0.5$, clonal | 0.0014 | 0.0026 | 0.0042 |
| $\mu=2$, clonal | 0.0015 | 0.0029 | 0.0045 |
| $\mu=0.5$, crossover | 0.0012 | 0.0022 | 0.0046 |
| $\mu=0.5$, free | 0.0012 | 0.0022 | 0.0054 |
| $\mu=0.05$, free | 0.0012 | 0.0021 | 0.0042 |

For evolved genotypes, $\tfrac2n\delta_1$ predicts $b_\text{new}$ well: 0.00143 against 0.00137 at $\mu=0.5$ clonal. For the
nulls it overestimates (0.0032 against 0.0026), probably because of cyclic attractors and only 5 sampled $J$.
Null B has more routes than null A. Evonet's null after a shift walks over the whole $d=2$ class (other phenotypes,
more fragile regions), so **population − null in `neigh_better` one generation after a shift is expected to be
negative, about −0.003**, for populations that were at equilibrium in a constant environment. The draft's grid reports
+0.005 one generation after a shift at $\mu=0.05$. Those populations had been through repeated shifts and were mostly not at
the optimum (`frac_optimal` 0.10–0.24), so carriers and entry points (Proposition 6) contribute. This is a
testable discrepancy (P7 below).

### 3.7 Summary of regimes

| regime | where the population sits on a plateau | preference for (O2) fewer deleterious | for (O3) milder | for (O5) more routes up |
|---|---|---|---|---|
| $NU\to0$ (Thm 1) | uniform on the class | none | none | none at stationarity; survivors depleted (Thm 5) |
| $NU\ll1$ (Prop 3.1) | tilt $e^{-2NU\delta}$ | $\propto 2NU\,\mathrm{Var}(\nu)$ | higher order | depleted (Thm 5) |
| $NU\gtrsim1$–$10$, clonal (Thm 3, §5) | Perron / FV law: robust, localised | strong, $\sigma\sim U\Delta\mu$ | weak, $\sigma\sim U^2\Delta c$; visible in profile shape | depleted (Thm 5 heuristic + Prop 7) |
| $r>0$ (§3.8) | as clonal at large $NU$; extra effects at intermediate $\theta$ | at least as strong (grid) | ? | depleted |

### 3.8 Recombination [Heuristic]

1. *[Theorem]* As $NU\to0$ the population is monomorphic, and recombination between identical genotypes is the identity.
   So all effects of $r$ vanish as $\theta=2NU_\text{neutral}\to0$; at small $\theta$ they are $O(\theta)$.
2. Mechanism at $\theta>0$: two segregating neutral variants $m,m'$ whose combination $g\oplus m\oplus m'$ is off the plateau
   ("cryptic" epistasis between neutral mutations). Recombination creates the combination, which costs each variant
   about $r\,p_{m'}s_1$. This disfavours genotypes whose neutral neighbours are not neutral with each other. Robust
   regions are typically "closed" under combination, so this aligns with (O2), as Azevedo et al. (2006) found.
3. *Data.* Grid: at $N\mu\le5$ recombining populations are much more robust than clonal ones
   ($\Delta\nu$ 0.02–0.04 against 0.004). In an equilibrium test on evonet itself (§5: $N=50$, $NU=1$, $6\times10^5$ generations,
   started from a uniform plateau genotype) crossover gave $\Delta\nu=0.021\pm0.005$ and clonal $0.027\pm0.005$.
   So the grid's recombination advantage at low $N\mu$ may be partly a transient of adaptation (recombining populations
   climbed as clouds) rather than a difference in stationary placement. Not resolved.

The draft's §3.3 conjecture (Result 1b with a recombination kernel) remains open. Mean-field linearisation
gives a kernel that depends on the population itself, so Theorem 3 does not apply directly.

---

## 4. Predictions

Columns refer to `stats.tsv`. $\Delta X$ means `neigh_X − null_X`.

**P1 (no free parameters).** At equilibrium in a constant environment, clonal populations at $NU\gtrsim10$, sampled
at $d=0$: `neigh_neutral` → 0.992, `neigh_mean_fitness` → 0.998, del1/del2 ≈ 0.007/0.001 (FV values,
Corollary 3.4). `mean_fitness` $\approx e^{-0.008\,U}$ (0.996 at $\mu=0.5$; 0.9996 at $\mu=0.05$). *Status:* matches the
grid at $\mu=0.5$ (0.99577 against 0.99601) and the transmission dumps (0.992).
**Distinguishes** Theorem 3 from "uniform placement + load", which predicts 0.978.

**P2 (the clock).** Neighbourhood placement is a function of $tU$, not $t$. Runs at different $\mu$ but equal
$N\mu$, compared at equal $t\mu$, give equal $\Delta\nu$. Equilibration needs $t\mu\gtrsim 10^3$ (Prop. 3.2;
$\tau\approx10^3$). Grid cells with $t\mu<10^3$ ($\mu\le0.05$) are transients.

**P3 (crossover in $NU$).** $\Delta\nu$ at equilibrium increases from 0 ($NU\to0$, slope $2N\mathrm{Var}(\nu)U\approx 0.01NU$)
to 0.036 (Perron). On evonet, $N=50$: $NU=1$ gives $0.027\pm0.005$ and $NU=10$ gives $0.023\pm0.004$ (all individuals,
including about 3% carriers). The grid at $N=1000$ gives 0.030 ($NU=50$) and 0.032 ($NU=500$). $NU=0.1$ ($2\times10^6$ generations, $tU=4000$): $0.014\pm0.009$, consistent with the tilt slope (+0.001) and with 0, so not decisive. The prediction that **$\Delta\nu$ depends on $N$ and $U$
only through $NU$** can be falsified by running $N=50$ and $N=500$ at equal $NU$.

**P4 (survivor conditioning).** On any plateau below the optimum, at any $N$ and $U$: `neigh_better` of populations still on the plateau
decreases with time since arrival (Thm 5.2), with initial slope $-\kappa U\,\mathrm{Var}(b)$ per generation
(Thm 5.3, SSWM). The plateau-leaving time has a decreasing hazard: in replicate runs, the distribution of time to the next
fitness increase is more skewed than exponential (coefficient of variation > 1). **Distinguishes** conditioning from
"selection for low-$b$ genotypes": conditioning needs no polymorphism and leaves $\Delta b<0$ even at $NU\ll1$, while
any selection-based mechanism vanishes there (Theorem 1).

**P5 (two places).** The selective difference between equal-fitness places is first order in $U$ for different robustness
and second order for different severity at equal robustness. In finite clonal populations it is reduced by
$(m_{2,A}-m_{2,B})/N$ (Prop. 4.3). Test: `compete.py`-type competitions between pairs of optimal networks matched on
$\nu$ but differing in del1/del2; the predicted winner probabilities follow Prop. 4.3.

**P6 (carriers and entry points).** $\Delta b>0$ in proportion to the carrier fraction (≈ `1 - frac_optimal` at
equilibrium); $\Delta\nu<0$ immediately after each upward step, decaying over about $\tau/U$ generations. Test: condition
the neighbourhood statistics on the individual's class and on time since the population's last increase in modal fitness.

**P7 (after a shift).** For populations equilibrated in a constant environment ($N=1000$, $\mu=0.5$), one generation after a 2-gene
shift: `neigh_better` ≈ 0.0014 against `null_better` ≈ 0.0045, so $\Delta b\approx-0.003$, *before* any conditioning (Prop. 7).
The deficit then deepens through conditioning (Thm 5). The two causes can be **separated in time**: the robustness
component is present at $t=0^+$ and scales with pre-shift $\Delta\nu$ (zero for $NU\ll1$). The conditioning component
appears only after $\sim1/(\kappa U\bar b)$ generations and is present at all $NU$.

**P8 (profile shape).** In evolved populations, severe deleterious mutations are depleted much more than mild ones
(FV: 22-fold for $\delta_{\ge2}$, 3-fold for $\delta_1$). Combined with Prop. 7, robust populations keep a nonzero
chance of some route after a shift: $P(b_\text{new}=0)\approx0.5\%$ against 7–13% for nulls (`out/shift.out`).

**P9 (real data).** Deep mutational scans or MPRA of regulatory sequences:
(i) natural sequences, against designed or random sequences of matched expression, have a lower fraction of harmful mutations. The deficit
is concentrated in large-effect mutations (P8), and its size grows with the species' $N_e\mu$ (P3).
(ii) The mutations that adapt a sequence to a new expression optimum come from its formerly harmful single
mutations (Prop. 7). Natural sequences have fewer of them than random sequences of matched function, roughly in proportion to
their excess robustness (P7). Candidate data: Vaishnav et al. 2022 (promoter model, all single mutants of
native and random promoters).

---

## 5. Numerical checks done

| claim | script | result |
|---|---|---|
| Lemma 1 | `check_qs_exact.py` | $\|e^{U(K-I)}-$ independent-site kernel$\|_\infty=9\times10^{-16}$ |
| Theorem 3 identities | `check_qs_exact.py` | $x_S$ = Perron($H$) to $5\times10^{-14}$; $E_x[h]=\lambda/w_0$ exactly; ≥ mean |
| Cor. 3.2 (draft O($U$) vs corrected O($U^2$)) | `check_qs_exact.py` | error ratios → 2 and → 4 |
| Theorem 5 (1)–(5) | `check_qsd_theory.py` | all hold; see §3.4 |
| Prop. 3.1, crossover in $NU$ (toy) | `check_finiteN.py`, `toy_nn_wf.c` | tilt OK for $NU\le0.3$; fails beyond; Perron reached by $NU\approx10$ |
| Prop. 4.3 | `check_twoplace_rv.py` | table in §3.3 |
| evonet $\tau_\nu$, Var | `nwtool walk`, `analyze_walk.py` | $\bar\nu=0.956$, sd 0.07, $\tau$ 750–1350 |
| evonet Perron limit | `nwtool fv` | $\nu=0.992$, independent of $M$ and start |
| equilibrium vs $NU$ on evonet | evonet copy, $N=50$, init on a randomised plateau genotype | $\Delta\nu$: $NU=1$: 0.027±0.005; $NU=10$: 0.023±0.004; crossover $NU=1$: 0.021±0.005 |
| Prop. 7 | `shift_experiment.py` | table in §3.6 |

`nwtool.c` compiles against evonet's `src/grn.c`, `src/population.c` and `src/params.c`, so it uses the exact map
and mutation kernel (build line in its header comment; compiled outside the tree).

## 6. Where I disagree with the draft (theory.md §2)

1. **Result 1a**: correct as a limit. Additions: exact only under power-law fixation (Moran); there is a
   first-order $NU$ tilt (Prop. 3.1); the relevant clock is $tU$ (Prop. 3.2), so the grid's low-$\mu$ cells are not
   equilibria; and the population average includes carriers and entry points, which have biased neighbourhoods
   whatever the regime (Prop. 6).
2. **Result 1b**: (a) uses Bernoulli mutation; under evonet's Poisson mutation the order-$U$ weight is
   $\phi+\tfrac12$ (Cor. 3.2, checked). (b) The expansion needs $U\ll\mathrm{gap}(K_{SS})$ and weak heterogeneity. On evonet's
   map the heterogeneity parameter is about 5 against a maximum effect of 0.044, so the order-0/order-$U$ picture is
   not quantitatively meaningful there. Replaced by the exact Theorem 3 and the Fleming–Viot computation.
   (c) "Order 1: only neutral connectivity" is right: it is the QSD of the null walk killed at non-neutral
   proposals (Cor. 3.1).
3. **Result 1c**: proof correct. Added monotonicity, initial slope, weak and strong-selection
   asymptotics. $\kappa\approx0.33N$ in evonet, not $2Ns$. The claim that routes upward "are used, not accumulated" is
   right, but incomplete: there is also a second, selection-based depletion that acts before any conditioning,
   because robustness removes future routes (Prop. 7).
4. **Result 1d**: $\sigma$ is right at leading order (the Poisson $\tfrac12$ cancels). Its finite-$N$ use is wrong: it
   misses the RV head start and the Gillespie variance drift (Prop. 4.3), which together explain the referee's
   $P=0.496$ at $N=100$, $u=0.01$ and most of the draft's "unexplained" clonal shortfall. Also, the draft's toy compares
   places with equal robustness only; the first-order effect of robustness (Theorem 4) is the dominant one in evonet.
5. **§2.4**: the shift flips 2 of 10 key genes, not 2 of 6.

## 7. Open problems

1. A finite-$N$ theory between Prop. 3.1 and Theorem 3, i.e. the full curve $\Delta\nu(NU)$. Long correlation times
   ($\tau\sim10^3$) may give a wide Lande-type window on evonet's map that a random landscape does not have.
2. Finite-$N$ clouds with $Nx_0=O(10)$ for Prop. 4.3 (Muller's-ratchet-like fluctuations of the peak class).
3. Recombination: a theorem for the $O(\theta)$ effect of $r$, and an equilibrium test at low $\theta$ (the $N=50$ result above
   suggests the grid's recombination advantage at low $N\mu$ is partly transient).
4. Cyclic attractors under `-cycle min` in Prop. 7.
5. The plateau QSD on evonet's own lower plateaus (FV with killing $\kappa b$, mode `nwtool fvq`, implemented but not run:
   it needs about $\kappa\tau$ rounds).
6. Link to idea 2: $h(g)$ (Theorem 3) is the mutational part of a genotype's reproductive value. Idea 2's
   long-term contribution of a fitness class is its class-level analogue.

## References

Asselah, Ferrari & Groisman (2011) J Appl Probab 48:322; Azevedo et al. (2006) Nature 440:87; Champagnat (2006) Stoch
Proc Appl 116:1127; Darroch & Seneta (1965) J Appl Probab 2:88; Gillespie (1974) Am Nat 108:145; Kimura (1962) Genetics
47:713; Lande (1976) Evolution 30:314; Sella & Hirsh (2005) PNAS 102:9541; van Nimwegen, Crutchfield & Huynen (1999) PNAS
96:9716; Wilke et al. (2001) Nature 412:331. *(Volume and page numbers from memory; check before citing.)*
