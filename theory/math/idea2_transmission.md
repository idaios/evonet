# Idea 2: how much fitness is transmitted, and who wins in the long run

A branching-process theory of fitness transmission in evonet

*Status.* Rigorous statements are marked **[theorem]** or **[proposition]**. Each gives its
assumptions, and its proof is in the text. Approximations are marked **[approximation]**,
with the dropped terms and their order. Every numerical claim names the script that produced it
(all scripts are in `theory/math/scripts/`, prefix `idea2_`). The draft `theory/theory.md`
(Results 2a–2d) is cited as "the draft". §6 lists where I disagree with it.

---

## 0. Summary for the PI

1. **The right object is a lineage, not a fitness class.** The expected number of descendants
   that an individual leaves $k$ generations later is the expected product of relative
   fitnesses along *one random line of descent*. That line is a "spine" that is mutated, and
   recombined with fit mates, exactly as evonet builds offspring (Theorem 2). This identity is
   exact in a large population. Everything else follows from it:
   * fitness at $k=1$;
   * one-generation transmission at $k=2$;
   * the mutational load (Haldane–Muller) at intermediate $k$;
   * the reproductive value as $k\to\infty$.
2. **Your hypothesis is right for short times and for genotypes with equal numbers of harmful
   mutations. It can be wrong in the long run.** Take two equally fit clones. The one with
   milder harmful mutations transmits more fitness in one generation. Over $1/\bar s$ to
   $1/(1-\rho)$ generations, however, the winner is the clone with *fewer* harmful mutations,
   whatever their size (Theorem 5).
   * If the mild clone pays for its mildness with more harmful mutations, it first gains and
     then loses. The crossing time has a closed form.
   * If the numbers are equal, the mild clone keeps a *finite head start*: the log odds rise
     by $U\,\Delta E[(1-s)/s]$. This is a gain in reproductive value, not in growth rate.
   * The one-generation advantage of the mild clone is predicted to be tiny in the existing
     competitions: a share of 0.508 at t = 5, against 0.503 observed. It cannot be resolved
     with 20 replicates per pair. The long-run reversal is large and confirmed. The spine
     formula predicts all 16 pairs at t = 100 with r = 0.998 (0.990 over the 8 conflicting pairs), no fitted parameter.
   * The recombination-rate law (point 4) was tested on new runs for r = 0.1–1.
3. **The known discrepancies are explained.**
   * **Class-1 individuals in clonal runs: 0.14 predicted, 0.04 observed.** The class-only
     theory assumes every class-1 lineage has the class-average chance of reverting. In
     evolved evonet networks, 76% of class-1 individuals are *control-bit knock-outs*
     (`p_better` = 0.0005 exactly). Their only way back is to flip the same control bit, which
     happens about once in 1000 generations. They have exactly zero descendants after 100
     generations. The genotype-level spine theory (Theorem 2, no fitted parameter) predicts
     0.050 (μ = 2) where 0.041 is observed. Theorem 4 proves that ignoring this
     heterogeneity always over-predicts the unfit class (Jensen's inequality).
   * **The draft's $A_k$ overshoots in clonal runs.**
     * The draft's derivation counts a harmful offspring born just before the census as
       costing as much as one born early. In fact the cost depends on the time left (exact
       identity, Theorem 7). Fixing this lowers the prediction.
     * The exact spine slopes are lower still: 2.44 / 4.12 at k = 5 / 10, against 2.30 / 4.02
       originally observed and 3.37 / 5.86 in the draft.
     * However, a 10×-offspring re-run (§3.7) shows that the *observed* slopes vary between
       runs by about as much as the theories differ: 3.7 / 4.7 at k = 5 / 10 in the new runs.
       Noise in the predictor is not the cause. So the "overshoot" itself is not reliably
       established. The data cannot yet decide between the draft and the spine theory; the
       theory is.
4. **Recombination limits the inheritance of fragility, with an exact operator.**
   * Under recombination with mates in linkage equilibrium, every genotype trait decomposes
     into gene-set components $A$. Each component is passed on with factor
     $(1-r)+r\kappa(A)$, where $\kappa(A)=2^{-|A|}$ (free) or $\tfrac12-\mathrm{span}(A)/(2(n-1))$
     (crossover).
   * So any heritable fragility persists at most with factor $1-r/2$ per generation, and its
     cumulative effect is at most $2/r$ generations' worth. This gives the draft's
     "$\le 4$", now proved.
   * The measured ratio $\rho_{\rm rec}/\rho_{\rm clonal}\approx0.71$ implies that about 70% of
     the variance in fragility is additive across genes.
   * For an individual carrying one deleterious allele, the long-term contribution relative to
     a fit individual is $a(1-q)/(1-aq)$, with $q=1-r/2$. With no fitted parameter it predicts
     0.197 / 0.380 / 0.551 / 0.711 at r = 0.1 / 0.25 / 0.5 / 1 (free recombination); new runs
     give 0.194 / 0.385 / 0.549 / 0.700.
5. **Fitness class versus fragility.** In clonal populations, one fitness class costs a factor
   of about 25 in long-term contribution. The spread in fragility among equally fit
   individuals costs about a factor of 1.6. With recombination the class penalty shrinks to
   about a factor of 2, and fragility almost vanishes (0.01–0.04). So *fitness ranks
   individuals; fragility ranks equally fit clonal lineages, and only over $1/(1-\rho)$
   generations*.

---

## 1. The model as implemented

### 1.1 Genotype, development, fitness (`grn.c`)

* **Genotype.** A genotype $g$ is $2n$ bit strings $R1_i, R2_i\in\{0,1\}^b$ ($i=0..n-1$).
  Bit 0 of each string is a control bit, bits $1..b-1$ are binding bits. So there are
  $L=2nb$ sites (200 in the experiments).
* **Interaction matrix.**
  $W_{ij}(g)=\mathbf 1[R1_i^{(0)}=1]\;\sigma_j\;\mathrm{popcount}\big((R1_i\gg1)\wedge(R2_j\gg1)\big)$,
  with $\sigma_j=+1$ if $R2_j^{(0)}=1$ (activator) and $-1$ otherwise (repressor).
* **Development.** $F_g(x)_i=\mathbf 1[\sum_jW_{ij}x_j>0]$, iterated from $x(0)=1\cdots1$
  until a state repeats (Brent). The attractor is a cycle $C(g)$ of period $\ge1$.
* **Fitness class.** With the default `-cycle min`,
  $d(g)=\max_{x\in C(g)}\#\{i<K: x_i\ne\text{target}_i\}$, with $K$ key genes ($K=n=10$).
* **Fitness.** $w(g)=f(d(g))$, $f(d)=e^{-d^p/\varsigma}$. In the experiments $p=1$ and
  $\varsigma=5$, so
  $$f(d)=e^{-d/5},\qquad f(d+d')=f(d)f(d') .\tag{1.1}$$
  With $p=1$, fitness is *multiplicative in mismatches*. Write
  $s_b:=1-f(b)$ for the selection coefficient of class $b$ against class 0:
  $s_1=0.181$, $s_2=0.330$, $s_6=0.699$.

### 1.2 Mutation (`population.c: mutate`)

* **Sites.** Each offspring receives $J\sim\mathrm{Poisson}(\mu)$ point mutations. Each picks a
  gene (uniform over $n$) and a region (uniform over 2), then flips the control bit with
  probability $p_c$ (0.01) or a uniform binding bit otherwise. A site $x$ is therefore hit with
  probability $\pi_x=p_c/(2n)$ (control: 0.0005) or $(1-p_c)/(2n(b-1))$ (binding: 0.0055).
* **Single-mutation kernel.** $K(g,g^x)=\pi_x$, where $g^x$ is $g$ with site $x$ flipped.
  Repeated hits on one site cancel.

**Lemma 1 [theorem].** The one-generation mutation kernel is
$$M_\mu=\sum_{j\ge0}e^{-\mu}\frac{\mu^j}{j!}K^j=e^{\mu(K-I)} .$$
It is symmetric and doubly stochastic. Its eigenfunctions are the Walsh characters
$\chi_S(g)=(-1)^{\sum_{x\in S}g_x}$, $S\subseteq\{\text{sites}\}$, with eigenvalues
$e^{-2\mu\pi(S)}$, where $\pi(S)=\sum_{x\in S}\pi_x$.

*Proof.* The first identity is the Poisson generating function. Write $K=\sum_x\pi_xF_x$ with
$F_x$ the flip of site $x$. Then $F_x\chi_S=(-1)^{\mathbf 1[x\in S]}\chi_S$, so
$K\chi_S=(1-2\pi(S))\chi_S$, and
$M_\mu\chi_S=\sum_j \mathrm{Pois}(j;\mu)(1-2\pi(S))^j\chi_S=e^{-2\mu\pi(S)}\chi_S$. $\square$

*In words:* one generation of evonet mutation is a continuous-time random walk on the
hypercube run for time $\mu$. A genotype property that depends on a set $S$ of sites is
forgotten at rate $2\mu\pi(S)$ per generation (checked: `idea2_toy_checks.py` §1, error
$4\times10^{-16}$).

### 1.3 Reproduction (`reproduce`)

Generation $t$ is $(g_1,\dots,g_N)$, with $\bar w_t=\frac1N\sum_iw(g_i)$. Each of the $N$
children is built independently:

1. Draw the first parent $P_1$ with $\Pr(P_1=i)=w_i/\sum_jw_j$.
2. With probability $r$ the child is recombinant. Draw $P_2$ the same way, independently
   ($P_2=P_1$ is allowed). Copy genes from the parents, each gene's $(R1_i,R2_i)$ as a unit:
   * **free:** each gene from either parent with probability ½;
   * **crossover:** $k\sim U\{1..n-1\}$, genes $<k$ from $P_1$, genes $\ge k$ from $P_2$.
3. Apply $M_\mu$, then develop and evaluate.

Generations do not overlap. Selection is on fecundity only.

The *spine step* $g\mapsto G_1$ is defined as one random offspring of $g$ in which $g$'s role
is randomised:

* with probability $1-r$, $G_1\sim M_\mu(g,\cdot)$;
* with probability $r$, draw a mate $h\sim\nu_t$, where $\nu_t(h)\propto w(h)\times$(frequency
  of $h$) is the fitness-weighted mate law. Set $G_1\sim M_\mu$ applied to
  $\mathrm{Rec}(g,h)$ or $\mathrm{Rec}(h,g)$, each with probability ½.

This is exactly what `offspring_distribution()` simulates for the `off_d*` and
`offspring_mean_fitness` columns.

### 1.4 Observables

* **Pedigree contribution** (`pedigree_contributions`). Fix an ancestor $i$ in generation $t$.
  Set $a_0=\delta_i$, then
  $a_{s+1}(c)=a_s(P_1(c))$ for a clonal child $c$ and $\tfrac12a_s(P_1(c))+\tfrac12a_s(P_2(c))$
  for a recombinant one. Then $c_k(i)=\sum_ca_k(c)$ over generation $t+k$, and
  $\sum_ic_k(i)=N$. For free recombination this is the expected share of $i$'s genes at a
  random locus. For crossover it is genealogical, not genetic.
* **`-lineage_out M`.** For every ancestor of a cohort the program writes:
  * `distance`;
  * the *exact* single-mutant aggregates `p_better`, `p_neutral`, `p_worse` and
    `neigh_mean_fitness` $q(g)=\sum_x\pi_xw(g^x)$;
  * $M$ simulated spine steps (`off_d*`, `offspring_mean_fitness`);
  * $c_1,c_2,c_5,\dots,c_K$.
* **`-trans`.** Counts of parent class to child class, $T_{\rm clonal}$ and $T_{\rm rec}$
  (once per parent), and class occupancies.
* **Parent–offspring columns.** `po_slope`, `po_slope_clonal`, `po_slope_recombinant`,
  `sel_diff` $=V_w/\bar w$, `trans_loss`.

### 1.5 Settings of the experiments

$n=b=10$, target 1100110011, $\varsigma=5$, $p=1$, $p_c=0.01$, $N=1000$,
$\mu\in\{0.05,0.5,2\}$, $r\in\{0,\tfrac12\}$ (free or crossover). The runs used:
`results/transmission` (10 runs per condition, cohorts from generation 1000 on) and
`results/compete` (150 optimal networks, $\mu=0.5$, clonal).

### 1.6 Simplifications and what they cost

| | simplification | where used | cost |
|---|---|---|---|
| S1 | **Branching approximation (BA):** the focal lineage is negligible in the population, so $\bar w_t$ and $\nu_t$ are given (deterministic) | Thms 2–8 | exact as $N\to\infty$ at fixed $k$. Fails once the lineage is a sizeable part of the population (lags comparable to the coalescence time). For μ = 2, clonal, the spine predicts 1.13 against 1.075 observed for the class-0 mean $c_{100}$ (§3.9). |
| S2 | stationary background ($\bar w_t\equiv\bar w$, $\nu_t\equiv\nu$) | Thms 3, 4, 7 | none once the population is at balance (generation ≥ 1000) |
| S3 | mates in linkage equilibrium across genes | Thm 6(b) | the eigen-relation holds only approximately with LD |
| S4 | infinite sites, no back mutation, multiplicative effects, fixed spectrum | Thm 5 | error $O(U/(sL_s))$ from site saturation, $O(\mu^2/L)$ from back mutation, and drift of the spectrum after $\sim1/(1-\rho)$ generations (quantified in §3.5) |

Nothing else is simplified. Cycles (`cycle min`), the control-bit asymmetry and $P_2=P_1$ are
all in the formulas.

### Notation

| symbol | meaning | simulator |
|---|---|---|
| $w(g)=f(d)$ | fitness, $f(d)=e^{-d/5}$ | `fitness`, `distance` |
| $s_b=1-f(b)$ | selection coefficient of class $b$ | |
| $\bar w$ | population mean fitness | `mean_fitness` |
| $\mu$, $M_\mu$ | Poisson mutation mean, one-generation kernel | `-mu` |
| $\pi_x$ | probability that a mutation hits site $x$ | |
| $r$ | probability that a child is recombinant | `-recomb` |
| $G_t$ | spine (one random line of descent) | `off_d*` = law of $G_1$ |
| $W_t=w(G_t)/\bar w$ | relative fitness along the spine | |
| $c_k(g)$ | expected pedigree contribution after $k$ generations | `c<k>` |
| $m(g)=E_g[w(G_1)]$ | transmitted (one-generation) fitness | `offspring_mean_fitness` |
| $\ell(g)=w(g)-m(g)$ | transmission loss | |
| $\bar w_g(j)$ | mean fitness of $g$'s descendants $j$ generations on | alone runs, `mean_fitness` |
| $v(g)$ | reproductive value, $\lim c_k(g)$ | |
| $\varphi_g(b)$ | mutational spectrum: P(random single mutant in class $b$) | `idea2_dfe` |
| $U(g)=\mu\,p_{\rm worse}(g)$ | deleterious mutation rate (number) | `p_worse` × μ |
| $\bar s(g)$ | mean severity of deleterious mutations | |
| $T$, $D$ | class transition matrix, $\mathrm{diag}(f(b)/\bar w)$ | `-trans` |
| $v_k=(DT)^k\mathbf 1$ | class-only prediction | |
| $\rho$ | per-generation persistence of a genotype trait | |
| $\kappa(A)$ | probability that all genes of set $A$ come from the focal parent | |

---

## 2. Definitions

**D1 (transmission of fitness).**

* *One generation:* the transmitted fitness $m(g)=E_g[w(G_1)]$, the expected fitness of a
  random offspring. The transmission loss is $\ell(g)=w(g)-m(g)$.
* *$k$ generations:* $\bar w_g(j)$, the pedigree-weighted mean fitness of $g$'s descendants
  $j$ generations on. So $\bar w_g(0)=w(g)$ and $\bar w_g(1)=m(g)$ (Cor. 2.1).
* *Long term:* the reproductive value $v(g)=\lim_kc_k(g)$, when it exists.

These are tied together by the exact telescoping identity
$$c_k(g)=\prod_{j=0}^{k-1}\frac{\bar w_g(j)}{\bar w}.\tag{2.1}$$
A long-term contribution is fitness, times one-generation transmission, times the
transmission of every later generation.

**D2 (mutational spectrum, fragility, severity).**

* $\varphi_g(b)=\sum_x\pi_x\mathbf 1[d(g^x)=b]$: the exact single-mutant class distribution.
  `p_better`, `p_neutral` and `p_worse` are its sums over $b<d$, $b=d$ and $b>d$.
* **Fragility (number):** $U(g)=\mu\,p_{\rm worse}(g)$, the rate of deleterious mutation per
  offspring (to first order in multiple hits).
* **Severity:** $\bar s(g)=\sum_{b>d}\varphi_g(b)\,(1-f(b)/w(g))/p_{\rm worse}(g)$.
* The one-generation mutational loss is $\ell(g)\approx w(g)\,U(g)\bar s(g)$ (Thm 5).

**D3 (persistence).** For a genotype function $\phi$ (e.g. $U$, or the one-step predictor of
§3.7), $\rho_\phi$ is the regression coefficient of $\phi(G_1)$ on $\phi(G_0)$ for $G_0$ drawn
from the population.

---

## 3. Results

### 3.1 One generation: exact for any N

**Theorem 1 [theorem; any $N$, $r$, $\mu$].** Let $\mathcal F_t$ be the state of generation $t$.
1. $E[c_1(i)\mid\mathcal F_t]=w_i/\bar w_t$.
2. $E[\bar w_{t+1}\mid\mathcal F_t]=\frac1N\sum_i\frac{w_i}{\bar w_t}\,m_t(g_i)$, where $m_t$
   uses the mate law $\nu_t$. Hence
   $$E[\bar w_{t+1}\mid\mathcal F_t]-\bar w_t=\frac{\mathrm{Cov}_t(w,m)}{\bar w_t}-\overline{\ell}_t ,\tag{3.1}$$
   with $\overline\ell_t$ the population mean of $\ell$.

*Proof.* (i) The expected number of children with $P_1=i$ is $Np_i$, with $p_i=w_i/\sum w$. A
fraction $1-r$ of them are clonal (weight 1), a fraction $r$ recombinant (weight ½). The
expected number with $P_2=i$ is $rNp_i$, weight ½. The sum is
$Np_i[(1-r)+r/2+r/2]=w_i/\bar w_t$.
(ii) A child's genotype is the spine step of $P_1$, with the role randomised. This holds because
$P_1$ and $P_2$ are exchangeable draws and $\mathrm{Rec}(P_1,P_2)$ is then distributed as
$\mathrm{Rec}$ with random role. So
$E[w(\text{child})]=\sum_ip_i\,m_t(g_i)$. Write $\sum_ip_im(g_i)=\overline m+\mathrm{Cov}(w,m)/\bar w$
and $\overline m=\bar w-\overline\ell$. $\square$

*In words:* selection acts on fitness, but what it moves is the *transmitted* fitness $m$.
Mean fitness rises by the covariance between how fit individuals are and how much fitness they
pass on, minus the average loss in transmission. This is the Price equation with $m$ as the
offspring trait.

*Relation to the draft (Result 2a).* The OLS identity
$\overline{w'}=a+\beta\,\overline{x}$ over the realised offspring is exact. So
$\Delta\bar w=\beta V_w/\bar w-\ell$ holds in expectation; (3.1) is its population form.
**Correction:** the pooled slope `po_slope` is *not* $(1-r)\beta_c+r\beta_r$. Mid-parent values
have half the variance of single-parent values. With equal intercepts,
$\beta=\frac{(1-r)\beta_c+(r/2)\beta_r}{1-r/2}$. In general the intercepts differ too, so
$\beta$ is not a fixed mixture of the two group slopes.

### 3.2 The many-to-one (spine) formula

**Theorem 2 [theorem under BA (S1); exact].** Let the background be given by $(\bar w_t,\nu_t)$.
Each individual $x$ of generation $t$ is the first parent of a $\mathrm{Poisson}(w(x)/\bar w_t)$
number of children (a fraction $r$ recombinant) and the second parent of a
$\mathrm{Poisson}(r\,w(x)/\bar w_t)$ number. Children are built as in §1.3 and reproduce
independently. Then
$$c_k(g)=E_g\Big[\prod_{t=0}^{k-1}\frac{w(G_t)}{\bar w_t}\Big],\qquad G_0=g,\tag{3.2}$$
where $(G_t)$ is the spine Markov chain of §1.3 with mate laws $\nu_t$.

*Proof.* By induction on $k$. For $k=0$ both sides are 1. A child of $g$ contributes
$c_{k-1}(\text{child})$ times its pedigree weight (1, or ½ for each parent of a recombinant). By
the branching property its expected future depends only on its genotype. The expected numbers
are:
* clonal children: $(1-r)w/\bar w_0$, with law $M_\mu(g,\cdot)$;
* recombinant children with $g$ as $P_1$: $rw/\bar w_0$, weight ½, law $\mathrm{Rec}(g,h)$;
* recombinant children with $g$ as $P_2$: $rw/\bar w_0$, weight ½, law $\mathrm{Rec}(h,g)$.

Summing, $c_k(g)=\frac{w(g)}{\bar w_0}E_g[c_{k-1}(G_1)]$ with the shifted background. Iterate.
$\square$

The Poisson offspring numbers are the $N\to\infty$ limit of WF sampling for a lineage of
bounded size. For fixed $k$, (3.2) is the limit of the WF expectation. I do not prove the rate
here; the numerical cost is in §1.6.

*In words:* to know how many descendants an individual will have, follow one imaginary line of
descent. Mutate it, and recombine it with random fit mates, as evonet does. Multiply the
relative fitnesses met along the way. The 1/2 in the pedigree count is exactly compensated by
the two parental roles. This is the "many-to-one" formula of branching-process theory, a
Feynman–Kac formula.

**Corollary 2.1 (exact laws).**
1. $c_1(g)=w(g)/\bar w_0$, and
   $$c_2(g)=\frac{w(g)}{\bar w_0}\cdot\frac{m(g)}{\bar w_1}.\tag{3.3}$$
   So the regression of $c_2$ on $(w/\bar w)(m/\bar w)$ has slope 1 at *any* fragility.
2. $\bar w_g(j)=E_g[w(G_j)\prod_{t<j}W_t]/E_g[\prod_{t<j}W_t]$: the descendants' mean fitness is
   the fitness along a spine *tilted* by survival.
3. **Clonal competition.** Two clones $A,B$ with initial shares $p,1-p$ in an infinite clonal
   population have
   $$\mathrm{share}_A(t)=\frac{p\,c_t(A)}{p\,c_t(A)+(1-p)\,c_t(B)}$$
   exactly, because the clones interact only through $\bar w_t$, which cancels. Equivalently,
   the log odds change by $\ln(\bar w_A(t)/\bar w_B(t))$ per generation, as in the draft.

*Proof.* (i) Take $k=1,2$ in (3.2). (ii) Use (2.1) and (3.2). (iii) Total offspring of clone
$A$ at $t$ $=Np\,c_t(A)$, by linearity. $\square$

**Check (competitions; `idea2_fk.c`, `idea2_compete_check.py`).** Eq. (3.2) was evaluated by
Monte Carlo (6000 spines each) for the 32 networks of `results/compete`. Nothing was fitted.
Predicted shares after 100 generations against observed: correlation 0.990, RMS error 0.036
over the 8 conflict pairs. Over all pairs, mean predicted share against observed:

| generation | 2 | 5 | 10 | 20 | 50 | 100 |
|---|---|---|---|---|---|---|
| observed (draft) | .502 | .503 | .488 | .420 | .233 | .159 |
| spine theory (3.2) | .504 | .508 | .487 | .415 | .252 | .174 |

The draft's prediction from runs of each network alone gives the same numbers. It is the
finite-$N$ estimate of the same quantity, $\bar w_g(j)$.

### 3.3 Clonal populations at balance: reproductive value and the reversible spine

**Theorem 3 [theorem; $r=0$, S1–S2, on any finite set of genotypes closed under the dynamics].**
Let $A=\bar w^{-1}\mathrm{diag}(w)\,M_\mu$. Let the population be at its mutation–selection
balance $x$ (left Perron vector, $xA=x$, so the Perron root of $\mathrm{diag}(w)M_\mu$ is
$\bar w$). Then:
1. **Reproductive value:** $v(g)=\lim_kc_k(g)=w(g)\,x(g)\big/\sum_hw(h)x(h)^2$. The RV of a
   genotype is its fitness times its frequency at balance.
2. **Reversible spine:** the size-biased spine $P(g,h)=A(g,h)v(h)/v(g)$ is a reversible
   Markov chain. Its stationary law is the *ancestral distribution*
   $\alpha(g)=x(g)v(g)\propto w(g)x(g)^2$ (Hermisson et al. 2002, PMID 12056863).

*Proof.* (i) $M_\mu$ is symmetric (Lemma 1). From $x\,\mathrm{diag}(w)M_\mu=\bar wx$, transposing
gives $M_\mu\,\mathrm{diag}(w)x^\top=\bar wx^\top$. Hence
$\mathrm{diag}(w)M_\mu(\mathrm{diag}(w)x^\top)=\bar w\,\mathrm{diag}(w)x^\top$: $wx$ is a
positive right eigenvector for the Perron root, so it is $v$ up to scale. Normalise by $x\cdot v=1$.
For an irreducible aperiodic $A$, $c_k=A^k\mathbf 1\to v\,(x\cdot\mathbf 1)=v$.
(ii) $\alpha(g)P(g,h)=x(g)A(g,h)v(h)\propto x(g)w(g)M_\mu(g,h)w(h)x(h)$, which is symmetric in
$g,h$. $\square$

*In words:* in a clonal population at balance, a genotype is worth its fitness times how
common it is. Common genotypes are the robust ones in the middle of their neutral networks.
The ancestors of today's population are even more concentrated there ($\propto wx^2$). This is
the bridge to idea 1: idea 1's neighbourhood effect is the statement that $x$, hence $v$,
favours good neighbourhoods. Checked exactly on a random 8-site landscape
(`idea2_toy_checks.py` §1: $v/(wx)$ constant to $10^{-12}$; detailed balance to $10^{-17}$).

Caveat: evonet's genotype space has $2^{200}$ points, so this balance is never reached. Over
the 100-generation horizon the operative statement is Theorem 2, at finite $k$.

### 3.4 Lumping into fitness classes, and why it fails

The class-only theory (draft Result 2c) replaces the spine by a Markov chain on classes with
the pooled transition matrix $T$: $c_k(a)\approx v_k(a)=((DT)^k\mathbf 1)(a)$.

**Theorem 4 [theorem; S1–S2; general nonnegative $A$ with left Perron vector $x>0$].** Let
$\bar A_{ab}=\sum_{g\in a,h\in b}x_gA_{gh}/\bar x_a$ be the $x$-weighted lumping, which is what
`-trans` estimates: $\bar A=DT$.
1. **What lumping gets right.** $\bar x\bar A=\lambda\bar x$: the growth rate and the class
   frequencies are exact. The class means of $c_1$ and $c_2$ are exact as well.
2. **Error identity.** For every $k$,
   $c_k-Ev_k=\sum_{j=0}^{k-2}A^j\varepsilon_{k-j}$. Here $E$ lifts a class function to genotypes
   and $\varepsilon_m:=AEv_{m-1}-Ev_m$ is the deviation of a genotype's one-step prediction from
   its class value. The first error in the class means appears at $k=3$.
3. **Quenched reversion.** Two-level model: class-0 genotypes have common value $V_0$, and
   class-1 genotype $j$ has fitness $a\bar w$ and reverts with its own probability $r_j$ per
   generation (otherwise it stays). Then $v_j=f(r_j)V_0$, with
   $$f(r)=\frac{ar}{1-a(1-r)} .$$
   $f$ is increasing and strictly concave. So the true class-1 mean satisfies
   $$\frac{E_x[v\mid 1]}{V_0}=E_x[f(r)]\;\le\;f(E_x[r])=\frac{\text{lumped }v_1}{V_0},$$
   with equality iff all $r_j$ are equal. To second order the relative error is
   $-a(1-a)\mathrm{Var}_x(r)/\big(\bar r\,(1-a+a\bar r)^2\big)$.
4. **The class chain forgets too fast.** Under Theorem 3, lump the reversible spine $P$ with
   weights $\alpha$. The collapsed chain $\bar P$ has spectral gap $\ge$ that of $P$.

*Proof.* (i) $\sum_a\bar x_a\bar A_{ab}=\sum_{h\in b}(xA)_h=\lambda\bar x_b$. $A\mathbf 1=w/\bar w$
is constant on classes, so $\Pi A\mathbf 1=\bar A\mathbf 1$ and $\Pi A^2\mathbf 1=\Pi A(E\bar A\mathbf 1)=\bar A^2\mathbf 1$,
where $\Pi$ is the class average and $\Pi AE=\bar A$.
(ii) Telescoping: $A^kE v_0-Ev_k=\sum_{j=0}^{k-1}A^j(AEv_{k-1-j}-Ev_{k-j})$, with $\varepsilon_1=0$.
$\Pi\varepsilon_m=0$ by (i), so $\Pi A^0\varepsilon=0$, and the first nonzero term in the class
mean is $\Pi A\varepsilon_{k-1}$, which needs $k\ge3$.
(iii) $v_j=a[r_jV_0+(1-r_j)v_j]$, which solves to $v_j=f(r_j)V_0$. Then
$f''(r)=-2a^2(1-a)/(1-a+ar)^3<0$; apply Jensen, and expand $f$ to second order.
(iv) For a reversible chain, the spectral gap is the minimum over non-constant $\phi$ of
$\mathcal E(\phi,\phi)/\mathrm{Var}_\alpha\phi$. The collapsed chain's Dirichlet form is the
restriction of $\mathcal E$ to class-constant functions. A minimum over a subspace is $\ge$ the
minimum over all functions. $\square$

*In words:* lumping by fitness class gets the growth rate and the first two generations right.
After that it acts as if each lineage redrew its genotype from its class every generation. A
lineage stuck on a genotype that cannot revert is treated as if it could. Because the payoff of
reverting is concave in the reversion rate, averaging the rates first always *over*-estimates
the long-term value of the unfit class.

**Check in evonet (`idea2_fk.c`, `idea2_fk_run.py`, `idea2_fk_analyse.py`).** Eq. (3.2) was
evaluated with each run's own $\bar w$, for every class ≥ 1 individual (4000 spines) and 150
class-0 individuals (2000 spines) of the final population of each run. Mean contribution of a
class-1 individual:

| μ, recombination | lag | 2 | 5 | 10 | 20 | 50 | 100 |
|---|---|---|---|---|---|---|---|
| 2, none | observed | 0.681 | 0.390 | 0.182 | 0.072 | 0.040 | **0.041** (±0.022) |
| | class-only $(DT)^k\mathbf 1$ | 0.691 | 0.412 | 0.220 | 0.143 | 0.136 | **0.136** |
| | spine theory (3.2) | 0.691 | 0.407 | 0.191 | 0.081 | 0.056 | **0.050** |
| 0.5, none | observed | 0.656 | 0.370 | 0.155 | 0.076 | 0.061 | 0.043 (±0.039) |
| | class-only | 0.676 | 0.383 | 0.168 | 0.069 | 0.056 | 0.056 |
| | spine theory | 0.676 | 0.379 | 0.154 | 0.044 | 0.024 | 0.022 |

With recombination the class-only theory is already close for class 1 (observed /
class-only / spine at k = 100):
* μ = 2 free: 0.571 / 0.576 / 0.567
* μ = 2 crossover: 0.561 / 0.576 / 0.563
* μ = 0.5 free: 0.574 / 0.570 / 0.561
* μ = 0.5 crossover: 0.560 / 0.569 / 0.562

(Spine values normalised so that the population mean is 1; see §3.7, item 4.) Theorem 6
explains why: recombination re-draws half of the spine's genes every generation, so the
lineage's memory of its genotype is short and lumping is nearly harmless.

**Class 2 is not resolved** (referee point). The class-only prediction overshoots there too:
0.398 against 0.335 observed (μ = 2, free). The spine theory does no better (0.41), and it is
much worse at μ = 0.5 crossover (0.45 against 0.20). The final populations contain only a few
class-2 genotypes (~10 per run), so the spine estimate rests on an unrepresentative sample.
Class-2 individuals mix two different cases: a single hit that costs two classes, and two
separable class-1 alleles. Only the second is helped by recombination. This is open (§7).

**The mechanism, measured.** In the clonal μ = 2 runs (5 runs, 12 880 class-1 ancestors),
76% of class-1 individuals have `p_better` = 0.0005 exactly. That is the weight of a *single
control bit*: these individuals are control-bit knock-outs (a gene's input switched off, or an
activator turned into a repressor). In evolved networks, binding-bit mutations are almost
always neutral (`p_worse` of class-0 individuals ≈ 0.009). So most harmful mutations are
control-bit flips, and their only reversal has probability
$\mu\cdot0.0005\approx0.001$ per generation.

Every one of these 9755 individuals has $c_{100}=0$. All long-term class-1 contribution comes
from the 21% with `p_better` ≥ 0.02 (mean $c_{100}$ = 0.13). The pooled $T(1\to0)$ = 0.030 is
an average over a bimodal mixture, exactly the situation of Theorem 4(iii). The quenched formula
applied to each class-1 genotype's own one-step reversion probability gives 0.088, against the
lumped 0.122 (μ = 2). This is about 40% of the gap. The rest comes from post-reversion
heterogeneity, which the full spine computation includes.

*Exact toy check* (`idea2_toy_checks.py` §2; 6 class-1 genotypes, reversion 0.001–0.3):
* true class-1/class-0 RV ratio 0.142; lumped 0.211; quenched formula 0.142 (exact);
* $\lambda$ and class frequencies identical to 6 digits;
* spectral gap 0.18 (genotype) ≤ 0.43 (collapsed).

### 3.5 Two equally fit clones: Haldane–Muller in time

**Theorem 5 [theorem under S1 and S4; clonal].** Assume:
* (H1) BA, $r=0$, founders of a clone all have fitness $w_0$ and no hits;
* (H2) each offspring receives new deleterious hits as a Poisson process with intensity
  $U\varphi(ds)$ on $(0,1]$, independent of the hits it already carries (infinite sites, no
  back mutation, spectrum fixed along the lineage);
* (H3) fitness is multiplicative: $w=w_0\prod_i(1-s_i)$.

Then the pedigree-weighted descendants $\tau$ generations on carry a Poisson process of hits
with intensity $\Lambda_\tau(ds)=U\frac{1-(1-s)^\tau}{s}\varphi(ds)$, and
$$\bar w(\tau)=w_0\exp\!\big(-U\,E_\varphi[1-(1-s)^\tau]\big).\tag{3.4}$$
For two clones started at equal shares, $\mathrm{share}_A(t)=1/(1+e^{-L(t)})$ with
$$L(t)=\sum_{\tau=1}^{t-1}\Big(U_B\,E_{\varphi_B}[1-(1-s)^\tau]-U_A\,E_{\varphi_A}[1-(1-s)^\tau]\Big).\tag{3.5}$$

*Proof.* Tilting a Poisson process with intensity $\Lambda$ by the multiplicative weight
$\prod(1-s_i)$ gives a Poisson process with intensity $(1-s)\Lambda(ds)$; this follows from the
Laplace functional. That is selection. Superposing an independent Poisson process $U\varphi$
is mutation. So $\Lambda_{\tau+1}=(1-s)\Lambda_\tau+U\varphi$ with $\Lambda_0=0$, which solves
to the stated $\Lambda_\tau$. By Campbell's formula,
$E\prod(1-s_i)=\exp(-\int s\,d\Lambda_\tau)$. Corollary 2.1(iii) then gives (3.5). $\square$

**Corollary 5.1 (three regimes).**
1. **One generation** ($\tau=1$): $m=\bar w(1)=w_0e^{-U\,E[s]}$. The ranking is by
   $U\bar s$, number times severity. Your hypothesis holds here.
2. **Load** ($\tau\gg1/s_{\min}$): $\bar w(\tau)\to w_0e^{-U}$. The ranking is by $U$ alone,
   whatever the severities (Haldane–Muller). $L(t)$ grows like $(U_B-U_A)t$.
3. **Conflict pairs** ($U_A>U_B$ but $U_AE_A s<U_BE_B s$): A gains first, peaks when
   $\bar w_A=\bar w_B$, and its share returns to ½ at
   $$t_\times\approx1+\frac{U_A E_A[(1-s)/s]-U_BE_B[(1-s)/s]}{U_A-U_B}\qquad(t_\times\gg1/s_{\min}).$$
4. **Equal numbers** ($U_A=U_B=U$, A milder): $L(\infty)=U\big(E_A[\tfrac{1-s}{s}]-E_B[\tfrac{1-s}{s}]\big)>0$
   is *finite*. The mild clone wins a head start in reproductive value, not a higher growth
   rate. Back mutation adds a growth-rate term of second order, $O(\mu^2/L)$ (draft 1d).

*Plain statement:* within a generation or two, the clone whose mutants are milder looks
better. Once its mutants have had time to be removed by selection, what counts is how *many*
harmful mutations each clone suffers per generation, not how harmful they are. Milder
mutations are only an advantage if they are not also more numerous.

**Limits and checks.**
* *Toy model* (`idea2_toy_checks.py` §3; 40 mild sites at $s=0.05$ against 20 severe at $0.5$,
  out of 200; exact infinite-population iteration):
  * μ = 0.5: shares at t = 5, 20, 50, 100 are 0.526 / 0.549 / 0.343 / 0.058 (exact) and
    0.526 / 0.546 / 0.320 / 0.043 (3.5).
  * μ = 2: the closed form errs once $U/s$ is comparable to the number of sites (saturation).
    Long-run $\ln(\lambda_A/\lambda_B)$ is −0.127 (exact) against −0.200 (H–M). So S4 needs
    $U/s\ll L_s$.
  * Equal $U$, no back mutation: $L(400)$ = 0.924 (exact) against 0.900 (formula).
* *evonet competitions* (`idea2_dfe.c` gives exact spectra; `idea2_compete_check.py`):
  * Deleterious hits are multiplicative to within 1%: P(double mutant in class 0)/$m_0^2$ =
    1.009, and E[$d$] of double mutants is 2.04× that of single mutants. So (H3) holds,
    thanks to (1.1).
  * The mean share over the conflict pairs follows (3.5) up to t = 20 (.505 / .509 / .486 /
    .398 against .502 / .503 / .488 / .420).
  * At t = 100, (3.5) predicts 0.038 against 0.159 observed, with per-pair correlation −0.26.
    Two pairs end at 0.41 and 0.57 where (3.5) predicts 0.02–0.03.
  * The failing hypothesis is "spectrum fixed along the lineage". Over ~$1/(1-\rho)$ ≈ 25
    generations (μ = 0.5), neutral mutations move each clone across its neutral network, and
    fragile clones drift to less fragile genotypes (§3.6). The spine formula (3.2) includes
    this and fits every pair (corr 0.99).

**The short-run advantage is real but too small to see in these data** (referee point:
observed 0.503 at t = 5). Both (3.5) and (3.2) predict only 0.508–0.509 at t = 5. The
mild network's edge lasts only until its own mild mutants accumulate, about one to three
generations. Its size is $\sum_\tau\Delta\ln\bar w(\tau)\approx0.03$ in log odds. The standard
error of a mean share over 8 pairs × 20 competitions is about 0.005, so 0.508 cannot be told
apart from 0.503 or from 0.5. A detectable test needs a larger contrast in $U\bar s$ at equal
$U$, i.e. the equal-$U$ head start of Cor. 5.1(4). For classes 1 against 6 at $U=0.1$, that
predicts a final share of 0.60 (log odds 0.1 × (4.52 − 0.43) = 0.41).

So there are three regimes: $t\lesssim1/\bar s$ is one-generation transmission;
$1/\bar s\ll t\ll1/(1-\rho)$ is Haldane–Muller; $t\gg1/(1-\rho)$ is the reproductive value of
the whole neutral network the clone can reach.

### 3.6 How fragility is inherited, and how recombination limits it

**Theorem 6 [theorem].**
1. **Mutation** (Lemma 1). For any genotype function $\phi=\sum_S\hat\phi(S)\chi_S$,
   $E_g[\phi(G_t)]=\sum_S\hat\phi(S)e^{-2\mu t\pi(S)}\chi_S(g)$ along the unselected clonal
   walk. Persistence is a mixture of exponentials, not geometric. Components on many sites are
   forgotten fastest.
2. **Recombination** (S3). Let the mate $h\sim\nu=\otimes_i\nu_i$, independent across genes and
   of $g$, and let $\phi=\sum_{A\subseteq\{0..n-1\}}\phi_A$ be the Hoeffding (ANOVA)
   decomposition with respect to $\nu$. Then
   $$E\big[\phi(\mathrm{Rec}_r(g,h))\big]=\sum_A\big[(1-r)+r\,\kappa(A)\big]\phi_A(g),$$
   where $\kappa(A)$ is the probability that all genes of $A$ come from $g$ (random role):
   $$\kappa_{\rm free}(A)=2^{-|A|},\qquad \kappa_{\rm cross}(A)=\tfrac12-\frac{\max A-\min A}{2(n-1)}\quad(A\ne\emptyset).$$
3. **Bound.** If $G_0$ is drawn from a population in linkage equilibrium, the per-generation
   regression of any genotype trait on itself through recombination is a variance-weighted
   mean of $(1-r)+r\kappa(A)$ over $A\neq\emptyset$. It is therefore at most $1-r/2$, with
   equality iff $\phi$ is additive across genes. For purely pairwise $\phi$ it is $1-3r/4$
   (free). The cumulative effect of a fragility deviation, $\sum_j\rho^j$, is at most $2/r$.

*Proof.*
(i) Lemma 1.
(ii) Given which genes come from $g$, say the set $B$: if $A\subseteq B$, $\phi_A$ is
unchanged. Otherwise $E_h[\phi_A]=0$, because Hoeffding components integrate to zero in each
argument under a product measure. Averaging over $B$ gives $\kappa(A)$.
*Free:* genes independent, $\kappa=2^{-|A|}$.
*Crossover:* as $P_1$, $g$ gives genes $<k$; as $P_2$, genes $\ge k$, with $k\sim U\{1..n-1\}$.
So $\kappa=\frac12\frac{n-1-\max A}{n-1}+\frac12\frac{\min A}{n-1}$. For a single gene this is
½ in both modes.
(iii) $\rho=\sum_{A\ne\emptyset}\kappa_r(A)\mathrm{Var}\phi_A/\sum_{A\ne\emptyset}\mathrm{Var}\phi_A$,
and $\kappa(A)\le\frac12$ for $A\ne\emptyset$. Then $\sum_j\rho^j=1/(1-\rho)\le2/r$. $\square$

Checks (`idea2_toy_checks.py` §4): $\kappa$ by enumeration of `recombine()`'s rules, $n=10$;
Monte Carlo of a pure (2,7) interaction gives 0.247 (theory 0.250, free) and 0.225 (0.222,
crossover).

*In words:* sex hands half of a lineage's genes to strangers every generation. Whatever makes
a genotype fragile is kept only if all the genes responsible stay together. A single-gene
weakness survives each recombination with probability ½. A two-gene interaction survives with
probability ¼ (free) or ½ minus their distance (crossover). So fragility is inherited for about
$2/r$ generations at most: 4 at $r=½$, and about 2.7 if it lives in gene pairs.

**What the data say.** Measured persistence (draft): clonal $\rho$ = 0.958 (μ = 0.5) and 0.887
(μ = 2); recombinant 0.66–0.68 and 0.63–0.64.
* *Clonal.* $\ln\rho\approx-0.06\mu$ to $-0.09\mu$, i.e. $2\pi(S)\approx$ 6–9 binding sites per
  "unit" of fragility, by (i).
* *Recombination.* The ratio $\rho_{\rm rec}/\rho_{\rm clonal}$ is 0.716 / 0.707 (free) and
  0.713 / 0.692 (crossover), just below the additive maximum 0.75 and above the pairwise 0.625.
  Writing it as $0.75x+0.625(1-x)$ gives $x\approx0.7$: **about 70% of the variance in
  fragility is additive across genes.** This fits §3.4: fragility is dominated by control-bit
  knock-outs, a mostly per-gene property (does silencing gene $i$ change the attractor?).
* *Plateau.* Observed fragility slopes level off at 2.0–2.8 under recombination, against the
  proved maximum of 4.

### 3.7 Fragility beyond one generation: an exact identity, and the overshoot explained

The draft's Result 2d regresses $c_k$, among equally fit individuals of a cohort, on the
one-step predictor $p_k(g)=\frac{w}{\bar w}\sum_bh_g(b)v_{k-1}(b)$. It predicts the slope
$A_k=(1-\rho^{k-1})/(1-\rho)$.

**Theorem 7 [theorem under S1–S2].** With $\varepsilon_m(g)=p_m(g)-v_m(d(g))$,
$$c_k(g)-v_k(d(g))=\sum_{j=0}^{k-2}\big(A^j\varepsilon_{k-j}\big)(g)\tag{3.6}$$
exactly. Here $A$ is the spine operator $(A\phi)(g)=\frac{w(g)}{\bar w}E_g\phi(G_1)$. The lag-$m$
one-step deviation $\varepsilon_m$ depends on $m$: a harmful offspring costs
$1-v_{m-1}(b)/v_{m-1}(0)$, which grows with the time $m-1$ left before the census.

*Proof.* Theorem 4(ii). $\square$

**Corollary 7.1 [approximation, first order].** Suppose deviations propagate as
$A^j\varepsilon_m\approx\rho^j\varepsilon_m$, and $\varepsilon_m\approx\beta(k,m)\varepsilon_k$ in
the regression sense. Then the slope is
$$A^{\rm corr}_k=\sum_{j=0}^{k-2}\rho^j\,\beta(k,k-j),\tag{3.7}$$
which is $\le$ the draft's $A_k$ whenever $\beta\le1$. The draft implicitly sets $\beta\equiv1$:
it treats a harmful offspring born just before the census as if it had the whole lag to fail.

*In words:* a robust individual gains from avoiding harmful offspring in *every* later
generation. But a harmful offspring born late in the window has little time to lose
descendants before the count is made. The draft counted every generation's harm at its
full long-run cost.

**Numbers** (`idea2_Ak_corrected.py` for $\beta$ from the lineage tables; `idea2_fk_analyse.py`
for the exact spine slopes; observed from the draft):

| μ = 2, clonal | k = 5 | 10 | 20 | 50 | 100 |
|---|---|---|---|---|---|
| observed | 2.30 ± 0.52 | 4.02 ± 0.73 | 5.56 ± 0.90 | 8.14 ± 1.00 | 8.97 ± 1.34 |
| draft $A_k$ | 3.37 | 5.84 | 7.94 | 8.82 | 8.85 |
| corrected (3.7) | 2.85 | 5.15 | 7.58 | 8.81 | 8.85 |
| spine theory, exact (3.2) | 2.44 ± 0.30 | 4.12 ± 0.72 | 6.33 ± 1.35 | 9.67 ± 2.32 | 12.3 ± 3.3 |

| μ = 0.5, clonal | k = 5 | 10 | 20 | 50 | 100 |
|---|---|---|---|---|---|
| observed | 2.14 ± 1.31 | 6.38 ± 1.98 | 8.58 ± 4.50 | 14.3 ± 5.3 | 17.8 ± 4.8 |
| draft $A_k$ | 3.75 | 7.63 | 13.3 | 20.9 | 23.5 |
| corrected (3.7) | 3.12 | 6.50 | 12.1 | 20.5 | 23.4 |
| spine theory, exact | 2.60 ± 0.42 | 5.03 ± 0.83 | 8.97 ± 1.53 | 16.1 ± 3.5 | 21.6 ± 5.5 |

(± for the spine theory: SD across runs; observed: 95% CI.) $\beta(5,m)$ for $m$ = 5, 4, 3, 2
is 1.00, 0.92, 0.80, 0.57.

With recombination (μ = 2) the exact spine slopes at k = 5, 10, 20 are 1.90 / 2.34 / 2.47
(free) and 1.99 / 2.44 / 2.57 (crossover). Observed: 1.32 / 1.89 / 1.92 and 2.20 / 2.68 / 2.78.
Draft: 2.29 / 2.69 / 2.74.

**Explanation of the known discrepancy, and how far the data can test it.**
1. **An algebraic omission in the draft.** Part of the overshoot is the $eta$ effect, fixed
   by (3.7). At μ = 2 clonal it closes 0.5 of the 1.07 gap at k = 5 and 0.7 of the 1.8 gap
   at k = 10.
2. **The theory itself predicts lower slopes than the draft.** The exact spine slopes (no
   persistence assumption, no fitted parameter) are lower again: 2.44 / 4.12 at k = 5 / 10.
   They matched the original observations (2.30 / 4.02). So with a correct treatment, the
   *theory* predicts a slower rise than the geometric $A_k$.
   * The remaining difference between (3.7) and the spine must come from the propagation step
     $A^jarepsilonpprox
ho^jarepsilon$. The measured $
ho$ (draft) comes from
     consecutive-generation regressions that use $v_{20}$ weights and only class-0 offspring.
   * The propagation that matters is the fitness-tilted operator $A$ acting on *all*
     offspring with lag-dependent weights. I wrote the nested Monte Carlo that measures it
     (`idea2_persist.c`, `idea2_persist_run.py`) but did not run it within this session's
     compute budget (open problem 2).
3. **The observed slopes are too noisy to arbitrate** (referee points). I re-ran the design
   with 10× more simulated offspring per ancestor ($M=2000$), μ = 2, 3 runs per condition,
   about 10 cohorts each (`idea2_slope_check.py`).
   * Noise correction changes the slopes by under 3%. So sampling noise in the predictor
     cannot be the cause of low slopes; the attenuation hypothesis is not supported for that
     source.
   * The slope at k = 2 is 1.49 ± 1.22 (clonal) and 2.09 ± 1.50 (free) (mean ± SD over runs).
     That is consistent with the exact value 1, but no more informative than the original
     0.70 / 0.53. The noise is in the realised $c_k$ (offspring numbers), not in the predictor.
   * At larger lags the new runs give 3.69 / 4.73 / 6.27 (clonal, k = 5 / 10 / 20; SD 0.3–1.2)
     and 3.23 / 3.78 / 4.04 (free). Both are above the original observations, and the free
     values reach the proved LE maximum of about 4 (Thm 6). Between-run spread is of the size
     of all the differences between the draft, (3.7) and the spine theory.

   Conclusion: **the realised within-class slope does not discriminate between the draft and
   the spine theory at the current replication.** Whether the original "overshoot" was real
   cannot be decided from it. The robust statements are these:
   * the theoretical slope is the spine value (3.2), not $(1-
ho^{k-1})/(1-
ho)$;
   * the draft's formula is algebraically biased upward by the $eta$ effect;
   * a discriminating test must compare theory and observation *on the same populations* with
     many more cohorts (≥ 50 runs, or $c_k$ averaged over many independent continuations of one
     population). Run-averaging $A_k$ across runs with different $
ho$, as the draft does, adds
     a further Jensen bias.

   The referee's constant ratio of ~0.69 between observed and $A_k$ is not reproduced in the
   new runs (ratios 1.1, 0.81, 0.79).
4. **Finite $N$ at long lags.** At μ = 2 and k ≥ 50 the spine theory is *above* the original
   observations (12.3 against 9.0). This is the finite-$N$ limit S1. In the infinite-$N$
   spine, robust lineages keep growing relative to a fixed $ar w$. In a population of 1000
   the population drifts to those genotypes itself, so $ar w$ tracks them (the class-0 mean
   $c_{100}$ is 1.13 in theory against 1.075 observed).
5. **IV slopes.** The draft's IV slopes (instrument $q$) are below the OLS ones (7.40 against
   8.97). By (3.6), that is expected: $q$ measures single-mutant quality only, while the
   lag-$k$ deviation also contains the multiple-hit and recombination parts of $h_g$. $q$ is
   therefore correlated with $arepsilon_k$ but not proportional to it across lags.

### 3.8 One deleterious allele under recombination

**Proposition 8 [proposition; S1, S3].** A lineage carries one deleterious allele in one gene,
which lowers its relative fitness to $a=w_1/\bar w$. Each generation the allele stays on the
spine with probability $q=(1-r/2)(1-\rho_{\rm rev})$, where $\rho_{\rm rev}$ is the per-generation
reversion probability. Mates do not carry it, and once it is lost the lineage is a typical
class-0 lineage of value $v_0$. Then
$$\frac{v_1}{v_0}=\frac{a(1-q)}{1-aq},\tag{3.8}$$
which is the same for free and crossover recombination ($\kappa(\{i\})=\tfrac12$ in both).

*Proof.* $v_1=a[(1-q)v_0+q\,v_1]$. $\square$

*In words:* with sex, a bad allele is shed within about $2/r$ generations, so its carrier
keeps more than half of the average long-term contribution. Without sex, the lineage must
revert by mutation, which in evolved networks is often almost impossible (control bits).

*Numbers.* μ = 2, $r=½$, $a=0.832$, $\rho_{\rm rev}\approx0$: $v_1/v_0=0.553$, so
$v_1=0.57$ with $v_0=1.033$. Observed 0.561 (crossover) and 0.571 (free). μ = 0.5:
0.54/1.009 gives 0.545; observed 0.56 and 0.57. Class-only theory: 0.58.

**Test across recombination rates** (`idea2_rsweep.py`; new runs with a scratch build;
μ = 2, N = 1000, 3000 generations, 3 runs per row; observed is $c_{50}$ of class 1 / class 0
from cohorts ≥ 1000). One parameter, $\rho_{\rm rev}=0.014$, is calibrated on the clonal row;
the segregation-only column has no parameter at all.

| r | mode | observed $v_1/v_0$ (± sd) | (3.8), $\rho_{\rm rev}=0$ | (3.8), $\rho_{\rm rev}=0.014$ |
|---|---|---|---|---|
| 0 | – | 0.064 ± 0.031 | 0 | 0.064 (calibration) |
| 0.1 | free | 0.194 ± 0.041 | 0.197 | 0.237 |
| 0.25 | free | 0.385 ± 0.029 | 0.380 | 0.402 |
| 0.5 | free | 0.549 ± 0.013 | 0.551 | 0.561 |
| 1 | free | 0.700 ± 0.005 | 0.711 | 0.713 |
| 0.1 | crossover | 0.231 ± 0.029 | 0.197 | 0.237 |
| 1 | crossover | 0.727 ± 0.017 | 0.710 | 0.713 |

The parameter-free segregation law fits free recombination to within 0.011 at every $r$.
Under crossover, values are 0.02–0.03 higher than under free recombination. A plausible cause
is class-1 defects that involve two linked genes, which crossover keeps together more often
($\kappa$ larger, Thm 6). The clonal row shows that reversion adds little in sexual
populations (the calibrated column is *worse* for free recombination). This is expected:
reversion helps mainly the revertible minority, which segregation would rescue anyway.

### 3.9 Fitness class against fragility

From (2.1), the log contribution splits additively into fitness, one-generation transmission
and later transmission. In numbers:

* **Clonal (μ = 2).** One class down costs $\ln(1.075/0.041)=3.3$ in log contribution. The
  most robust fifth of class-0 individuals beats the most fragile fifth by 0.60 (of ~1) after
  100 generations, about 0.5 in log.
* **Recombination.** One class down costs $\ln(1.03/0.56)=0.6$ in log (Prop. 8). Fragility
  differences cost 0.01–0.04.

The structural reason: the class penalty is $-\ln\frac{a(1-q)}{1-aq}$, with $1-q$ the rate at
which the defect is shed. The fragility penalty is
$\Delta\varepsilon\sum_j\rho^j\le\Delta\varepsilon\cdot2/r$. In evolved populations
$\Delta\varepsilon$ is small, because the spread of one-step losses among class-0 individuals
is of order $\mu\cdot\mathrm{sd}(p_{\rm worse})\cdot s_1\approx2\times0.014\times0.18=0.005$
at μ = 2. So fitness always dominates across classes. Fragility matters among equally fit
*clonal* lineages over $1/(1-\rho)$ generations.

### 3.10 Finite N

**Proposition 9 [theorem for (i); approximation for (ii)–(iii)].**
1. In a clonal WF population of any size, $\lim_{k\to\infty}c_k(i)=N\,\mathbf 1[i$ is the
   ancestor of the whole future population$]$. So $E[c_\infty(i)]=N\cdot P_{\rm fix}(i)$:
   long-term contribution *is* fixation probability, and $c_\infty\approx v$ under S1 recovers
   $P_{\rm fix}\approx v/N$.
2. **The fragility advantage needs time to build up, and drift cuts that time short.** Under
   (3.6), a fragility deviation $\Delta\varepsilon\propto\mu$ builds up over
   $1/(1-\rho)\approx1/(c\mu)$ generations, with $c\approx0.06$–0.09 (§3.6). In a population
   of effective size $N_e$, a lineage's contribution is settled after $O(N_e)$ generations.
   So the total effect is $\approx\Delta\varepsilon\cdot\min(1/(c\mu),N_e)\propto\min(1/c,\,N_e\mu)$.
   Selection on fragility among equally fit clonal genotypes saturates at
   $N_e\mu\approx1/c\approx10$–15 and is proportional to $N_e\mu$ below that. This matches the
   transition seen for idea 1 ($N\mu\approx5$–50) and the $N\mu\gtrsim30$ threshold of
   Forster, Adami & Wilke (2006).
3. **Background selection in mutant clouds.** In clonal clouds only the least-loaded class
   leaves long-term descendants, so $N_e\approx N e^{-U/\bar s}$ (Charlesworth 1993, PMID
   8375663). The evolved evonet populations have $U\approx0.005$–0.02 and $\bar s\approx0.2$,
   so this is negligible. It matters for the less robust candidates of `results/compete`
   ($U$ up to 0.15, $\bar s\approx0.2$: $N_e\approx0.5N$). That accounts for the extra drift
   the draft noted in its two-place experiment.
   Muller's ratchet (clicks once $Ne^{-U/\bar s}\lesssim10$) would add a further penalty to
   clones with many mild mutations. It is stopped by compensation unless $N\lesssim100$.

*Proof of (i).* In a clonal WF population all individuals eventually share one ancestor in
generation $t$, so $a_k\to$ the indicator of that ancestor at every individual, and
$c_k(i)\to N\mathbf 1[\cdot]$. Take expectations. $\square$

---

## 4. Predictions

All are in quantities the simulator outputs, unless marked "data".

* **P2.1 (exact calibration).** For any $N$, $r$, μ, regress $c_2$ on
  $(w/\bar w)(\texttt{offspring\_mean\_fitness}/\bar w)$: slope 1, intercept 0 (Cor. 2.1). The
  current estimates (0.53–1.07, CI ±0.3–0.7) are consistent but noisy; `-lineage_out 2000`
  would test it sharply. A failure would mean a bug in the pedigree or offspring code, not in
  the theory.
* **P2.2 (unfit clonal lineages are dead ends unless reversible).** Clonal, μ = 2:
  * mean $c_{100}$ of class-1 individuals is 0.05 ± 0.01 (spine), not 0.14 (class-only);
  * individuals with `p_better` = 0.0005 (control-bit knock-outs) have $c_{100}\approx0$;
  * individuals with `p_better` ≥ 0.02 carry it all.

  *Distinguishing test:* raising `-p_ctrl` makes knock-outs revertible. Their per-generation
  reversion becomes $1-e^{-\mu p_c/(2n)}$, and class-1 RV should rise as $f(r)$ of Theorem 4(iii).
  The class-only theory predicts only the change through the pooled $T$.
* **P2.3 (segregation law).** $v_1/v_0=a(1-q)/(1-aq)$ with $q=1-r/2$. Free and crossover are
  equal. **Tested** for r = 0.1–1 (table in §3.8): parameter-free agreement within 0.011 for
  free recombination, 0.02–0.03 above it under crossover. Predicted next: μ = 0.5 gives $a=0.822$;
  r = 0.25 should give 0.366.
* **P2.4 (persistence of fragility).** $\rho_{\rm clonal}\approx e^{-c\mu}$ with
  $c\approx0.06$–0.09. $\rho_{\rm rec}\le(1-r/2)\rho_{\rm clonal}$, and
  $\ge(1-r)\rho_{\rm clonal}$ under LE. The fragility slope plateaus at
  $\le2/r$; at r = 0.1 that is up to 20, so recombination at low rates should barely limit it.
* **P2.5 (shape of the fragility slope).** It rises more slowly than geometric. It follows the
  spine curve, e.g. at μ = 2 clonal: 2.4 / 4.1 / 6.3 at k = 5 / 10 / 20. This distinguishes the
  theory from the draft (3.4 / 5.8 / 7.9).
* **P2.6 (competitions).** For two equally fit clones with exact spectra:
  * shares follow (3.5) up to $t\approx1/(1-\rho)$ (≈ 25 generations at μ = 0.5), then (3.2);
  * conflict pairs cross ½ at $t_\times$ from Cor. 5.1(3);
  * **equal-$U$ pairs** (equal `p_worse`, different severities) plateau at the share
    $\mathrm{logistic}\big(U\,\Delta E[(1-s)/s]\big)$ instead of trending.

  For evonet classes, $(1-s)/s$ = 4.52 (class 1), 2.03 (class 2) and 0.43 (class 6). For
  example, $U=0.1$ with all class-1 against all class-6 hits gives a final share of 0.60.
  *Distinguishing:* a growth-rate theory predicts a trend, the head-start theory a plateau.
* **P2.7 (N dependence).** The long-lag fragility slope rises with $N\mu$ and saturates near
  $N\mu\approx10$–15 (Prop. 9(ii)). Test: μ = 0.5 clonal, N = 20, 50, 200, 1000.
* **P2.8 (data: microbes and viruses).**
  * Deep mutational scans of two functional variants of equal fitness give $p_{\rm del}$, the
    DFE, and hence $U=\mu p_{\rm del}$ and $E[s]$.
  * Short competitions (≲ $1/\bar s$ generations) should be ranked by $U E[s]$, the mean mutant
    fitness. Long ones, in mutator backgrounds or RNA viruses at high μ, should be ranked by
    $p_{\rm del}$.
  * The crossover time follows Cor. 5.1(3).
  * The outcome freezes once the variants drift on their neutral networks (Wilke et al. 2001,
    survival of the flattest, is the long-time limit).
  * Falsifier: long competitions ranked by mean mutant fitness rather than $p_{\rm del}$ at
    equal $w_0$ and $t\gg1/\bar s$.
* **P2.9 (data: sexual species).** The long-term contribution of a carrier of one deleterious
  allele of effect $s$ is $\approx a(1-q)/(1-aq)$ with $q=1-r/2$ for an unlinked allele. With
  free recombination, fragility variance is inherited at rate $\le1-r/2$ per generation. In
  pedigree studies (e.g. Bonnet et al. 2022), the regression of grand-offspring robustness
  measures on grandparent measures should fall as $\rho^2$, with $\rho\le3/4$ for obligately
  sexual species.

## 5. How everything depends on N, μ and r

| | small $N\mu$ ($\lesssim1$) | large $N\mu$, clonal | large $N\mu$, $r>0$ |
|---|---|---|---|
| one-generation transmission $m$ | $w(1-U\bar s)$ | same | same, plus recombination load $r\,[w-E\,w(\mathrm{Rec})]$ |
| class-1 RV | reversion-limited | quenched, $\approx0.05$ at μ = 2 | $a(1-q)/(1-aq)\approx0.55$ |
| fragility persistence $\rho$ | $e^{-c\mu}$ | $e^{-c\mu}$ | $\le(1-r/2)e^{-c\mu}$ |
| long-run fragility effect | $\propto N_e\mu$ (drift-limited) | saturates, $\Delta\varepsilon/(c\mu)$ | $\le2\Delta\varepsilon/r$ |
| equal-fitness competition | drift | H–M phase, then network RV | groups dissolve, so per-allele (Prop. 8) |

## 6. Disagreements with the draft

1. **2a.** `po_slope` $\ne(1-r)\beta_c+r\beta_r$ (§3.1). The identity itself is correct.
2. **2c.** It is right for $k\le2$ and for the growth rate (Thm 4(i)). Beyond that it is
   biased in a known direction: it always over-predicts the unfit class (Thm 4(iii)). In
   clonal evonet populations the bias is a factor of 3, explained by irreversible control-bit
   knock-outs.
3. **2d.**
   * The formula omits the lag dependence of the one-step deviation (Thm 7). Persistence is not
     geometric along the selected lineage.
   * The text's "$\rho=(1-r)\rho_c+r\rho_r/2$" is consistent with the estimator only if
     $\rho_r$ is the regression on the *mid*-parent. The code regresses on each parent
     separately, which already includes the ½.
   * "$\rho\le3/4$" is true, but needs linkage equilibrium (Thm 6). It is sharper for epistatic
     fragility (5/8 for pairwise).
   * The empirical test is weaker than presented. The within-class slope has a large
     between-run variance (§3.7, item 3), and the $\rho$ estimator mixes $v_{20}$ weights with
     class-0-only offspring.
   * The class-only overshoot for classes 2–3 with recombination is real, and not explained
     here (§3.4).
4. **2d, two clones.** "Later terms approach the difference in load" holds only until the
   spectra drift, $t\ll1/(1-\rho)$. After that the shares freeze (Thm 5 checks). The draft's
   alone-run predictor is correct because it estimates (3.2), not because of Haldane–Muller.
5. **Interpretation of "fitness is transmitted".** The draft speaks of $\beta$ as heritability
   of fitness. In the spine picture, what is inherited is the genotype. Fitness transmission
   is the expected fitness along a selected lineage, and it is not a property of the class.

## 7. Open problems

0. Class 2–3 reproductive values under recombination: separate single two-class hits from two segregating class-1 alleles (§3.4).

1. A rate for S1: the $O(k/N)$ correction to (3.2), and the long-lag deficit at μ = 2. This
   is probably a coupled spine–population (Moran-type) diffusion.
2. A theory of the persistence kernel $R(j)$ of fragility along the *tilted* spine. It is a
   mixture of exponentials (Thm 6(i)) modified by selection. It sets the whole
   competition time course after $1/\bar s$.
3. Theorem 6 with linkage disequilibrium in the mate pool. LD between co-adapted genes would
   raise $\rho_{\rm rec}$ above the LE value.
4. Recombination between competing clones of *related* genotypes: when do groups of equal
   fitness behave as alleles, and when as clones?
5. Link to idea 1 (`idea1_neighbourhoods.md`). Theorem 3 says the genotype-level RV is
   $\propto wx$; idea 1 asks which neighbourhoods raise $x$. A joint theory would predict the
   neighbourhood statistics of ancestors ($\propto wx^2$), measurable by restricting `-neigh`
   to individuals with $c_{100}>0$.

## Scripts

| script | what |
|---|---|
| `idea2_fk.c` | spine (Feynman–Kac) Monte Carlo of $c_k(g)$ with the evonet map (scratch build against `src/grn.c`, `src/population.c`) |
| `idea2_fk_run.py`, `idea2_fk_analyse.py` | runs it on `results/transmission` final populations; the class tables and spine slopes |
| `idea2_dfe.c` | exact single and double mutant class spectra |
| `idea2_compete_check.py` | competitions: one-generation, Haldane–Muller (3.5), spine (3.2) against observed |
| `idea2_Ak_corrected.py` | $\beta(k,m)$ and the corrected $A_k$ (3.7) |
| `idea2_persist.c`, `idea2_persist_run.py` | persistence of the fragility deviation along the selected lineage (written, not yet run) |
| `idea2_toy_checks.py` | exact small-matrix checks of Lemma 1 and Thms 3–6 |
| `idea2_rsweep.py` | recombination-rate sweep testing (3.8) (scratch build of evonet) |
| `idea2_slope_check.py` | re-run with M = 2000 offspring per ancestor: k = 2 slope, noise correction, IV |

## References

* Hermisson J, Redner O, Wagner H, Baake E (2002) Mutation–selection balance: ancestry, load,
  and maximum principle. *Theor Popul Biol* 62:9–46. PMID 12056863 (checked).
* Charlesworth B (1993) The effect of deleterious mutations on neutral molecular variation.
  *Genetics* 134:1289–1303. PMID 8375663 (checked).
* Price GR (1970) Selection and covariance. *Nature* 227:520–521 *(standard, not re-verified)*.
* Haigh J (1978) The accumulation of deleterious genes in a population — Muller's ratchet.
  *Theor Popul Biol* 14:251–267 *(standard, not re-verified)*.
* Kimura M, Maruyama T (1966) The mutational load with epistatic gene interactions in
  fitness. *Genetics* 54:1337–1351 *(standard, not re-verified)*.
* Forster, Adami & Wilke 2006; Wilke et al. 2001; Bonnet et al. 2022: as verified in
  `theory/theory.md`.
