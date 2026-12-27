# Network dynamics of evonet and the landscape inputs of the evolutionary theory

Scope: the genotype → attractor → fitness map of `src/grn.c` and the mutation and
recombination operators of `src/population.c`, and from them the population-genetic inputs.
These are the distribution of fitness effects (DFE), neutrality, epistasis and recombination
load. Neighbourhood selection (idea 1) and fitness transmission (idea 2) are covered in
`idea1_neighbourhoods.md` and `idea2_transmission.md`. §6 lists what this note supplies to each.

Status labels: **[R]** rigorous (proof given); **[C]** controlled approximation (error order
stated); **[H]** heuristic; **[N]** numerical result (script named). Default parameters
throughout: $n=10$, `bits` $=b=10$ (so $B=b-1=9$ binding bits), target `1100110011`,
$s=5$, $p=1$, `-p_ctrl` $=0.01$, `-init_state` all ones, all genes key genes, `-cycle min`.

All scripts are in `theory/math/scripts/` (prefix `netdyn_`). Outputs are quoted below.

---

## 1. The model, exactly as implemented

### 1.1 Notation

| symbol | meaning | code |
|---|---|---|
| $n$ | genes | `-n` |
| $b$, $B=b-1$ | bits per region; binding bits per region | `-bits` |
| $c_i\in\{0,1\}$ | bit 0 of $R1_i$: gene $i$ is *open* (reads inputs) | `r1[i]&1` |
| $a_i\in\{0,1\}^B$ | bits $1..B$ of $R1_i$: binding sites of gene $i$ | `r1[i]>>1` |
| $\sigma_j\in\{\pm1\}$ | bit 0 of $R2_j$: $+1$ activator, $-1$ repressor | `r2[j]&1` |
| $m_j\in\{0,1\}^B$ | bits $1..B$ of $R2_j$: binding motif of product $j$ | `r2[j]>>1` |
| $\alpha_i=\lvert a_i\rvert$ | number of binding sites of gene $i$ | |
| $W_{ij}$ | $c_i\,\sigma_j\,\langle a_i,m_j\rangle$ (integer) | `interaction()` |
| $s(t)\in\{0,1\}^n$ | developmental state; $s(0)=\mathbf 1$ | `init_state` |
| $v_k(s)$ | channel signal $\sum_j \sigma_j m_{jk} s_j$ | |
| $h_i(s)$ | field $\sum_j W_{ij}s_j = c_i\langle a_i, v(s)\rangle$ | |
| $F$ | update $F(s)_i=\mathbf 1[h_i(s)>0]$ (synchronous; tie $h=0$ → off) | `develop_step` |
| $\mathcal T,\ P$ | transient length, period of the attractor reached from $\mathbf 1$ | `find_attractor` |
| $T\subseteq[n]$ | genes on in the target ($\lvert T\rvert=6$ at default) | `-target` |
| $d$ | $\max$ over attractor states of the mismatches to the target | `dist` |
| $w$ | $e^{-d^p/s}$ (`-cycle min`); for `-cycle mean`, the cycle average of $e^{-d^p/s}$ | `evaluate` |
| $O$ | open genes with $\alpha_i>0$ (*responsive* genes) | |
| $D(S)$ | $\sum_{j\in S}\sigma_j$, net sign of a gene set $S$ | |
| $V$ | the set of all genes (= the initial state) | |
| $r$ | number of repressors among on-target genes | |
| $\mu$, $p_c$ | Poisson mean number of mutations; `p_ctrl` | `-mu`, `-p_ctrl` |

### 1.2 Development (verified line by line against `grn.c`)
* $W_{ij}=0$ if $c_i=0$, otherwise $\pm\mathrm{popcount}(a_i\wedge m_j)$ with the sign of
  $\sigma_j$. Self-regulation ($i=j$) is included.
* Synchronous threshold update with a strict inequality: $s_i(t+1)=1\iff h_i(s(t))>0$.
* Start at $s(0)=\mathbf 1$. Iterate until a state repeats; Brent's algorithm returns the
  exact period $P$ and the first cycle state reached. The code walks the cycle from that
  state; the phenotype is the first state of maximal $d$ (`-cycle min`), and $d$ is that
  maximum.
* $w=\exp(-d^p/s)$; at $p=1$, $\log w=-d/s$ is *additive in $d$*. Any epistasis in
  log fitness therefore comes from the genotype–phenotype map.

### 1.3 Mutation and recombination
* `mutate`: an offspring receives $K\sim\mathrm{Poisson}(\mu)$ successive flips. Each flip
  picks a gene uniformly, a region ($R1$/$R2$) with probability 1/2 each, and then the
  control bit with probability $p_c$ or a uniformly chosen binding bit otherwise. So the
  single-flip kernel is
  $$\kappa(\text{site})=\frac{1}{2n}\Big[p_c\,\mathbf 1_{\text{bit}=0}+\frac{1-p_c}{B}\mathbf 1_{\text{bit}\ge1}\Big],$$
  which is symmetric ($g\to g'$ and $g'\to g$ are equally likely). Repeated hits cancel.
* `recombine` (with probability `-recomb`, second parent also fitness-sampled): the
  unit of inheritance is the **gene** $(R1_i,R2_i)$. Under *free* recombination every one of
  the $2^n$ masks is equally likely, so with probability $2^{1-n}$ the child is a clone.
  Under *crossover*, $k\sim U\{1..n-1\}$; genes $<k$ come from the first parent and genes
  $\ge k$ from the second.

### 1.4 Verification of the re-implementation (`netdyn_check.py`) [N]
`netdyn_core.c` is an independent implementation. It uses the factorised channel form
(Prop. 1), and a visited-stamp table rather than Brent's algorithm. It agrees with:
(a) a pure-numpy matrix implementation: 0 mismatches in 5000 genotypes over
$(n,b)\in\{(3,3),(4,5),(10,10),(12,6),(16,31)\}$, comparing period, $d$, phenotype and
transient;
(b) the simulator's own pop dumps: **0 mismatches in 60 000** random (generation 0) and
evolved (generation 5000) genotypes, comparing period, $d$, phenotype and fitness;
(c) `-neigh`: 40 genotypes, with $p_c\in\{0.01,0.2,0.5\}$ and $b\in\{4,7,10\}$, agree to the
6-digit print precision;
(d) operators: 600/600 recombinants are consistent with gene-level crossover or free
recombination. Under `-p_ctrl 0.2`, 20.1% of single mutations hit a control bit, and the
R1:R2 ratio is 371:391.

---

## 2. Definitions

* **Neutral** (fitness-neutral) mutation: $d$ unchanged. With `-cycle min` and any $p$,
  equal fitness is the same as equal $d$. It is what `-neigh` counts.
* Stricter classes, nested: **W-neutral** ($W$ unchanged) ⊂ **trajectory-neutral** (the
  whole developmental path from $\mathbf 1$ unchanged) ⊂ **attractor-neutral** (the same
  attractor set) ⊂ fitness-neutral.
* **Neutral set** $N_d=\{g: d(g)=d\}$. Its connectivity is under the single flips of §1.3.
* **Silent state** $\mathbf 0$ (all genes off). It has $d=\lvert T\rvert$ ($=6$).
* **Margin** of gene $i$ at state $s$: $h_i(s)$. On genes need $h\ge1$, off genes $h\le0$.
  Gene $i$ is *marginal* if $h_i\in\{0,1\}$.
* **Support graph** $G$ (used in Prop. 5): edge $j\to i$ iff $c_i=1$ and $a_i\wedge m_j\ne0$.
* **Epistasis** for two sites $x,y$: $e_{xy}=d_{xy}-d_x-d_y+d_0$. Log-fitness epistasis is
  $\varepsilon_{xy}=-e_{xy}/s$ (at $p=1$). $e>0$ is **synergistic** (the double mutant is worse
  than multiplicative); $e<0$ is **antagonistic**.
* **Recombination failure**: the recombinant of two parents with equal $d$ has a different $d$.
  **Recombination load**: $1-\mathbb E[w_\text{rec}]/w_\text{parents}$.
* $P_\text{del},P_\text{neu},P_\text{ben}$: $\kappa$-weighted fractions of single mutants with
  larger, equal or smaller $d$. Neutrality $\nu=P_\text{neu}$.

---

## 3. Results

### 3.1 Exact structure of the map

**Proposition 1 (channel factorisation) [R].** Let $C=\mathrm{diag}(c)$ and
$\Sigma=\mathrm{diag}(\sigma)$, and let $A$ and $M$ be the $n\times B$ matrices with rows $a_i$
and $m_j$. Then $W=C\,A\,M^\top\Sigma$ and $\operatorname{rank}W\le\min(n,B)$. The field is
$h(s)=C\,A\,v(s)$ with $v(s)=M^\top\Sigma s\in\mathbb Z^B$.
*Proof.* $W_{ij}=c_i\sigma_j\sum_k a_{ik}m_{jk}$. $\square$

*Plain language.* A network is not $n^2$ independent interactions. It has $B$ shared
"binding channels". Each active gene adds its sign to every channel in its motif, and each
gene sums the channels it has sites for. Every gene therefore listens to the *same* $B$
signals, which makes genes strongly correlated (see Theorem 7).

**Proposition 2 (silent state, closed genes) [R].**
(i) $F(\mathbf 0)=\mathbf 0$: the silent state is a fixed point of every genotype.
(ii) If $c_i=0$ or $a_i=0$, then $s_i(t)=0$ for all $t\ge1$.
(iii) Genes with $m_j=0$ never influence anyone.
(iv) Hence, for $t\ge1$, $s(t)\subseteq O$. A closed gene's $R2$ acts only at the single
step $t=0\to1$.
*Proof.* (i) $h(\mathbf 0)=0$, which is not $>0$. (ii) The row of $W$ is zero, so $h_i\equiv0$.
(iii) The column of $W$ is zero. $\square$

*Plain language.* "All genes off" is a trap that every network has. In random networks it is
the most common outcome: **62.3%** of random genotypes end silent at default [N]. Silencing
costs $d=\lvert T\rvert=6$, i.e. fitness $e^{-6/5}=0.30$. This collapse is the main source
of large-effect mutations and of antagonistic epistasis (§3.4).

**Proposition 3 (cryptic sites; W-neutral fraction) [R].** A flip leaves $W$ unchanged if it
hits (a) a binding bit of $R1_i$ with $c_i=0$; (b) binding bit $k$ of $R2_j$ when no open
gene has a site at $k$; or (c) binding bit $k$ of $R1_i$ when no gene has motif bit $k$.
For a uniformly random genotype the expected W-neutral fraction is
$$(1-p_c)\Big[\tfrac14+\tfrac12(3/4)^n+2^{-(n+2)}\Big]+O(p_c2^{-B}).$$
*Proof.* The weight of the $R1$ binding bits is $(1-p_c)/2$, and a gene is closed with
probability 1/2, which gives (a). (b): channel $k$ is unread by gene $i$ with probability
$1-\tfrac12\cdot\tfrac12=\tfrac34$, independently over genes. (c): channel $k$ is unwritten
with probability $2^{-n}$, the gene is open with probability 1/2, and the cases are
disjoint. $\square$
Check [N]: formula 0.2756, empirical 0.2771. At an evolved optimum with the four off-target
genes closed, (a) alone gives $0.99\cdot\tfrac12\cdot\tfrac4{10}=0.198$; observed 0.19–0.21.

*Plain language.* About a quarter of all mutations, and about a fifth at an evolved optimum,
change literally nothing in the network. They are the binding sites of switched-off genes.

**Proposition 4 (trajectory criterion and margins) [R].** Let $\mathcal V$ be the set of
states visited from $\mathbf 1$ (transient and cycle). A mutation is trajectory-neutral iff
$F'(s)=F(s)$ for all $s\in\mathcal V$. Per class, with $\delta=\pm1$ the direction of the flip:
* $R2_j$ binding bit $k$: $h_i(s)$ changes by $\delta\sigma_j$ for every open $i$ with
  $a_{ik}=1$ and every $s$ with $s_j=1$. The mutation is trajectory-neutral iff no such
  $(i,s)$ is marginal in the crossing direction ($h_i=0$, $\delta\sigma_j=+1$; or $h_i=1$,
  $\delta\sigma_j=-1$).
* $R1_i$ binding bit $k$ ($c_i=1$): $h_i(s)$ changes by $\delta v_k(s)$. Gene $i$ flips at
  $s$ iff $h_i(s)$ and $h_i(s)+\delta v_k(s)$ lie on different sides of $1/2$.
* $\sigma_j$ flip: $h_i(s)$ changes by $-2\sigma_jW_{ij}s_j$. Closing gene $i$ is neutral iff
  $h_i\le0$ on $\mathcal V$. Opening it is neutral iff $\langle a_i,v(s)\rangle\le0$ on
  $\mathcal V$.

**Corollary 4a [R].** If all genes are key genes and $d(g)=0$ with fixed point $s^*$, then
every mutation that breaks the fixed-point property of $s^*$ is deleterious. Hence
$P_\text{del}\ge$ the $\kappa$-weight of mutations that make some gene cross its margin at
$s^*$.
*Proof.* With $K=n$, $s^*$ is the only state with $d=0$. If the mutant's attractor had $d=0$,
all its states would equal $s^*$, which is then a fixed point of the mutant: a
contradiction. $\square$
Check [N] (`netdyn_features.py`): on evolved optima the attractor-only margin predictor has
precision 1.000. Its sensitivity is 0.64 for clonal populations, where the rest are
transient/basin effects at step 1, and 1.000 for sexual ones.

*Plain language.* A regulatory mutation matters only if some gene is "on the fence"
($h\in\{0,1\}$) at a step the embryo actually goes through. At the optimum, every mutation
that unbalances a fence at the final state is harmful.

**Proposition 5 (all-activator networks) [R].** If $\sigma_j=+1$ for all $j$, then
$F(S)=N^+(S)$, the out-neighbourhood of $S$ in the support graph $G$. $F$ is monotone. The
trajectory from $\mathbf 1$ decreases, $\mathcal T\le n$, $P=1$, and the attractor is the
greatest fixed point
$$S^*=\{i:\ i \text{ is reachable in } G \text{ from a directed cycle (self-loops included)}\}.$$
*Proof.* With nonnegative weights, $h_i(S)>0\iff\exists j\in S: c_i=1,\ a_i\wedge m_j\ne0$, so
$F(S)=N^+(S)$. Monotone: $S\subseteq S'\Rightarrow N^+(S)\subseteq N^+(S')$. Then
$F(\mathbf 1)\subseteq\mathbf 1$ and induction give a decreasing chain, which stabilises
within $n$ steps at the greatest fixed point (Knaster–Tarski). A set with $S=N^+(S)$ has
every element with an in-neighbour inside the set, so every element has backward walks of
every length and is reachable from a cycle. Conversely, the set of nodes reachable from
cycles is a fixed point, so it lies in the greatest one. $\square$
Check [N]: 20 000 random all-activator networks ($n=2..10$, $b=2..7$): 0 violations.
Enumeration: max period 1 among all-activator genotypes in all six exhaustive systems.

**Corollary 5a (robustness at an all-activator, closed-off optimum) [R].** Suppose the off-
target genes are closed, all genes are activators and $d=0$. Then a binding mutation is
deleterious iff it deletes an edge $j\to i$ (a 1→0 flip of the unique shared bit of
$a_i\wedge m_j$) whose loss leaves some on-target gene unreachable from every cycle of $G$.
Adding edges is always neutral: closed genes have no in-edges.

*Plain language.* In networks made only of activators, development cannot oscillate. The
genes that end up on are exactly those fed by a self-sustaining loop of activation.
Robustness means redundancy: every target gene is fed by several overlaps and loops, so no
single binding mutation cuts it off. Sexual populations evolve almost all-activator
networks (97% activators among on-target genes, Table 3), where this description is exact.

### 3.2 Random genotypes: the global-sign reduction

**Proposition 6 (exact step-1 law) [R].** For a uniformly random genotype, gene $i$ with
$c_i=1$ and $\alpha_i=\alpha$, with $q$ repressors among the $n$ genes:
$$\Pr[s_i(1)=1]=\Pr\big[\mathrm{Bin}(n\alpha,\tfrac12)>q\alpha\big].$$
*Proof.* At $s(0)=\mathbf 1$, $h_i=\sum_j\sigma_jX_j$ where the $X_j=\lvert a_i\wedge m_j\rvert$ are
i.i.d. $\mathrm{Bin}(\alpha,\tfrac12)$ and independent of $\sigma$. Then $-X_j\overset d=X_j-\alpha$,
so $h_i+q\alpha\sim\mathrm{Bin}(n\alpha,\tfrac12)$. $\square$
Check [N]: at $b=10$, simulated $0.2350\pm0.0004$ vs formula 0.2355. Also $b=4$: 0.1906 vs
0.1905; $b=31$: 0.2461 vs 0.2455.

**Theorem 7 (global-sign reduction) [R + C].** Condition on $(c,\sigma)$ and draw the binding
bits uniformly. Fix a state $S$ with $K=\lvert S\rvert$ and $D(S)\ne0$, and an open gene $i$ with
$\alpha_i=\alpha$. Then
$$\Pr\big[\operatorname{sign}h_i(S)\ne\operatorname{sign}D(S)\big]\le e^{-\alpha D(S)^2/(2K)},
\qquad \text{averaged over }\alpha:\ \le\Big(\tfrac{1+e^{-D^2/(2K)}}{2}\Big)^{B}.$$
Consequently, if $D(V)\ne0$ and $D(O)\ne0$, then with probability at least
$1-2n\big(\tfrac{1+e^{-1/(2n)}}{2}\big)^B-n2^{-B}$:
* if $D(V)<0$ or $D(O)<0$, the attractor is **silent**;
* if $D(V)>0$ and $D(O)>0$, the attractor is the **fixed point $O$** (all open genes on).

*Proof.* $h_i(S)=\sum_{j\in S}\sum_{k\in a_i}\sigma_jm_{jk}$ is a sum of $K\alpha$ independent terms,
each in an interval of length 1, with mean $\alpha D/2$. Hoeffding's inequality gives the first
bound. Averaging $e^{-\alpha t}$ over $\alpha\sim\mathrm{Bin}(B,\frac12)$ gives the second;
$D^2\ge1$ and $K\le n$ give the uniform version. Dynamics: if every open gene follows the sign
of $D$ at the two states $V$ and $O$, then $s(1)\in\{\emptyset, O\}$ and $s(2)=s(1)$ or
$\emptyset$, as listed. The union bound covers $2n$ gene-state pairs, and $n2^{-B}$ covers
$\alpha_i=0$. $\square$

*Controlled approximation [C].* By the CLT the per-gene error is
$\approx\Phi\!\big(-\lvert D\rvert\sqrt{\alpha/K}\big)\approx\Phi\!\big(-\lvert D\rvert\sqrt{B/(2K)}\big)$, with relative
error $O((K\alpha)^{-1/2})$. The reduction therefore holds once $B\gg B^*=2K/D^2$. At default
($B=9$) it is poor for $\lvert D\rvert=1$ ($\Phi(-0.87)=0.19$) and excellent for an evolved
on-set ($K=6$, $D=4$: $\Phi(-3.5)=3\times10^{-4}$). Accuracy of the predictor on random
genotypes, among those with $D(V),D(O)\ne0$ (69.5%) [N, `netdyn_meanfield.py`]:

| $b$ | 3 | 4 | 6 | 10 | 16 | 24 | 31 |
|---|---|---|---|---|---|---|---|
| P(correct) | .779 | .771 | .798 | .869 | .926 | .959 | .973 |

**Corollaries [R in the limit; C at finite $B$].** Take $B\to\infty$:
1. P(cycle) → 0, since cycles need tie states $D=0$. At default P(fixed point) = 0.923
   (periods 2/3/4: 5.9/1.3/0.4%). P(fixed) rises with $b$ beyond $b=10$ (0.956 at $b=31$).
2. P(silent) → $\Pr[D(V)\le0\lor D(O)\le0]$ (ties excepted). As $n\to\infty$,
   $(D(V),D(O))/\sqrt n$ is bivariate normal with correlation $1/\sqrt2$, so
   $\Pr[\text{both}>0]=\tfrac14+\tfrac{\arcsin(1/\sqrt2)}{2\pi}=\tfrac38$:
   **P(silent) → 5/8 = 0.625** and **E[#genes on] → $\tfrac38\cdot\tfrac n2=3n/16$**.
   Observed at $b=31$: 0.616 and 1.88 for $n=10$ (prediction 1.875); P(silent) is 0.609 at
   $n=16$.
3. The phenotype is determined by the $2n$ **control bits** alone. $d$ equals the number of
   key genes with $c_i\ne t_i$ when the attractor is $O$, and $\lvert T\rvert$ when silent.
   Hence $P(d=0)\approx2^{-n}\Pr[D(V)>0,D(T)>0]=2.6\times10^{-4}$, vs observed
   $2.9\times10^{-4}$ ($4\cdot10^6$ genotypes). The bound obtained by splitting ties 1/2 is
   $3.7\times10^{-4}$.

*Plain language.* With long binding regions, a gene's input is dominated by one number: how
many active genes are activators minus how many are repressors. All open genes then agree.
Either everything open is on, or the network falls silent. Binding sequences then hardly
matter, and the phenotype is set by the on/off "control" bits and the activator/repressor
signs. At the default `bits=10` this already holds for evolved networks, whose
activator-minus-repressor balance is large, but not for random ones near balance.

**Random-genotype statistics (default) [N, `netdyn_random.py`, $10^6$ genotypes].**
P(fixed) 0.923; P(silent) 0.623; mean transient 1.48 (67% reach the attractor after one
step); mean $d$ 5.70. Distribution of $d$ for $d=0..10$: .0003 .0029 .013 .037 .069 .095
**.704** .054 .020 .004 .0004. The spike at $d=6$ is the silent state. Scaling in $n$ and $b$
(full table in the script output): P(silent) decreases slowly to ≈0.61; P(fixed) is lowest
at $b\approx6$–10 and grows with $n$ (0.99 at $n=4$, $b=3$; 0.89 at $n=16$, $b=6$).
Derrida sensitivity at the attractor (mean number of genes whose next state changes after
one gene flip): 0.75 for random non-silent networks (ordered side of critical), **0.04 /
0.006** for evolved clonal / sexual networks (deeply frozen).

### 3.3 Neutral sets [N + C]

* **Size.** $\lvert N_d\rvert=2^{L}\Pr_\text{random}(d)$ with $L=2nb=200$. In the large-$B$ limit
  $\log_2\lvert N_0\rvert\approx L-n-\log_2(1/\Pr[D(V)>0,D(T)>0])=L-n-1.9$. Almost all of the
  loss is the $n$ control bits that must match the target.
* **Connectivity.** Exhaustive enumeration (`netdyn_enum.py`) of
  $(n,b)=(2,3),(2,4),(3,3),(2,6),(3,4),(4,3)$, up to $1.7\times10^7$ genotypes. **Every
  optimal set $N_0$ is a single connected component**, and every level set has a giant
  component holding $\ge99.7\%$ of it. Only extreme-$d$ sets have a few tiny components.
  Large-$B$ argument [H]: $N_0\approx\{c=\mathbf 1_T\}\times\Sigma_0\times\{\text{almost all binding bits}\}$,
  with $\Sigma_0=\{\sigma:D(V)>0,D(T)>0\}$ an up-set of the hypercube and hence connected.
* **Internal structure (important for idea 1).** $N_0$ is partitioned by two integers, $k$
  (open off-target genes) and $r$ (repressors among on-target genes), and neutrality is
  nearly a function of $(k,r)$ [N, `netdyn_phases.py`, uniform measure on $N_0$]:

| uniform on $N_0$ | $k=0$ (91.8%) | $k=1$ (7.3%) | $k=2$ (0.8%) | $k=3$ |
|---|---|---|---|---|
| mean $\nu$ | 0.966 | 0.836 | 0.748 | 0.618 |

| $k=0$, by $r$ | $r=0$ (5%) | $r=1$ (32%) | $r=2$ (53%) | $r=3$ (9%) |
|---|---|---|---|---|
| mean $\nu$ | 0.994 | 0.988 | 0.958 | 0.897 |

  Moves between macro-states need control-bit or sign mutations (rate $\mu p_c/(2n)$ per gene).
  Binding bits mix fast inside a macro-state.

### 3.4 Mutational effects (DFE) [N, exact over all 200 single mutants, `netdyn_dfe.py`]

**Table 1. Random genotypes by $d$** (400 per class; weights $\kappa$).

| $d$ | $P_\text{neu}$ | $P_\text{del}$ | $P_\text{ben}$ | E[Δd∣del] | traj-neutral | W-neutral |
|---|---|---|---|---|---|---|
| 0 | .957 | .043 | 0 | 3.08 | .907 | .202 |
| 1 | .955 | .043 | .003 | 2.72 | .912 | .215 |
| 2 | .949 | .047 | .004 | 2.32 | .896 | .225 |
| 3 | .948 | .046 | .007 | 1.96 | .896 | .242 |
| 4 | .938 | .049 | .014 | 1.66 | .878 | .252 |
| 5 | .936 | .045 | .019 | 1.04 | .874 | .275 |
| 6 | **.986** | .005 | .009 | 1.38 | .911 | .296 |
| 8 | .905 | .009 | .087 | 1.04 | .833 | .287 |
| 10 | .918 | 0 | .082 | – | .848 | .295 |

DFE at a random optimum ($d=0$): P(Δd = 1, 2, 3, 4, 5, 6) = .020, .004, .002, .001, .001,
**.015**. It is **bimodal**: single-gene losses ($s=1-e^{-1/5}=0.18$) and collapses to the
silent state ($s=0.70$). By class, the fraction deleterious is: R1 control 0.985, R2 sign
0.33, R2 binding 0.051, R1 binding 0.023. P(fixed point → cycle) = 0.013.

**Table 2. Evolved optima** (results/transmission, generation 5000, ≈290 individuals at
$d=0$ per condition).

| condition | $P_\text{del}$ | Δd=1 | Δd=6 | $\nu$ (sd) | R2-sign neutral | → cycle |
|---|---|---|---|---|---|---|
| $\mu$=0.05 clonal | .044 | .026 | .0085 | .956 (.066) | .68 | .023 |
| $\mu$=0.5 clonal | .0078 | .0068 | .0005 | .992 (.007) | .85 | .0008 |
| $\mu$=2 clonal | .0079 | .0066 | .0004 | .992 (.009) | .87 | .0009 |
| $\mu$=0.5 free | .0061 | .0060 | 0 | .994 (.004) | .97 | .0001 |
| $\mu$=0.5 crossover | .0067 | .0056 | .0010 | .993 (.015) | .96 | .0001 |

**Theorem 8 (control-bit floor) [R].** If all key genes are on target ($d=0$), closing any
on-target key gene is deleterious. Hence
$$P_\text{del}\ \ge\ \frac{p_c\,\lvert T\cap K\rvert}{2n}\quad(=0.003\text{ at default}).$$
At a *closed-off* optimum in the global-sign regime, opening an off-target gene also turns it
on, so $P_\text{del}=\frac{p_c}{2}+\frac{p_c}{2}\pi_\sigma+(1-p_c)\beta_b$ [C]. Here
$\pi_\sigma$ is the fraction of sign flips that push $D(V)$ or $D(T)$ to $\le0$, and
$\beta_b=O(e^{-\text{const}\cdot BD^2/K})$ is the binding contribution.
*Proof of the bound.* A closed gene is off for $t\ge1$ (Prop. 2), but the target has it on;
the weight of these sites is $\lvert T\rvert p_c/(2n)$. $\square$
Data [N]: at $\mu\ge0.5$ or with recombination, $P_\text{del}=0.006$–$0.008$, of which
$\approx p_c/2=0.005$ is control bits (R1 control is deleterious with probability 0.997–1.000)
and $\beta_b\approx0.001$–$0.003$.

*Plain language.* Evolution makes the network almost perfectly robust to changes in binding
sequences, with 99.9% of binding mutations neutral. It cannot buffer the "on/off switch" of a
gene: switching off a needed gene, or on an unneeded one, always costs fitness. The harmful
mutation rate therefore has a floor set by how often switches mutate ($p_c$). Population
fitness is pinned to that floor.

**Answers to Q2 [N].**
* *Fitter more fragile?* Not by the count of harmful mutations: $P_\text{del}\approx0.045$ is flat for
  $d\le5$. By *severity*, yes: E[Δd∣del] falls from 3.1 at $d=0$ to 1.0 at $d=5$, because a
  collapse costs $6-d$. The silent class $d=6$ is the most robust ($\nu=0.986$). Among
  equally fit genotypes, evolved optima are 6× less likely than random optima to suffer a
  deleterious mutation (0.007 vs 0.043).
* *Diminishing returns.* At $p=1$ every beneficial step $d\to d-1$ multiplies fitness by
  $e^{1/5}$, so there is no diminishing returns in effect size. The *supply* of beneficial
  mutations falls toward the optimum: $P_\text{ben}$ = .019, .014, .007, .004, .003 at $d$ = 5..1.
* *Network features* (`netdyn_features.py`). Binding mutations in closed genes: never
  deleterious. In random non-silent networks the probability of a change in $d$ is 0.058 for
  $R2$ binding of a regulator that is ON at the attractor, 0.024 when it is off (it acts only
  in the transient), and 0.045 for $R1$ binding of an open gene. In evolved optima these are
  0.003 / 0.001 / 0.005 (clonal) and 0.001 / 0 / 0.001 (sexual).
* *Bits scaling* (`netdyn_meanfield.py`, $p_c=0$). P(binding mutation changes $d$) ≈
  $0.28/B$ over $B=2..30$ (×B = 0.16–0.32; non-silent networks ≈0.5/B). This supports draft
  Result 0. Theorem 7 implies the true asymptotics are $e^{-cBD^2/K}$ for decided states, and
  the $1/B$ law is pre-asymptotic for $B<B^*\sim 2K$ (open problem 1).

### 3.5 Epistasis [N, `netdyn_epistasis.py`, all 19 900 site pairs, κ⊗κ weights]

| genotypes | mean $e$ (random pair) | P(both del) | mean $e$ ∣ both del | syn / ant / 0 among del×del | P(neu×neu → del) | P(sign epistasis) |
|---|---|---|---|---|---|---|
| random $d=0$ | −0.031 | .0080 | −2.45 | .01 / .98 / .01 | .0039 | .0017 |
| random $d=3$ | −0.025 | .0073 | −2.17 | .01 / .96 / .03 | .0035 | .0016 |
| evolved $\mu$=.05 clonal | −0.039 | .0095 | −2.85 | .03 / .94 / .03 | .0034 | .0021 |
| evolved $\mu$=.5 clonal | −0.0003 | .0001 | −0.59 | .02 / .58 / .39 | .0002 | 0 |
| evolved $\mu$=.5 free | −0.0001 | .00004 | −0.11 | .03 / .12 / .84 | .0001 | 0 |

*Revised (Dec 2026).* The table above uses 40 genotypes per set, too few for a stable synergy share. With 1000 genotypes
per set (`paper2/figures/fig2.py`, table cached in `results/figcache/fig2/C_epistasis_100.tsv`), syn / ant / 0 among
del×del is .025 / .926 / .049 (random $d=0$), .025 / .926 / .049 (evolved $\mu$=.05 clonal), .033 / .787 / .180
(evolved $\mu$=.5 clonal) and .020 / .200 / .779 (evolved $\mu$=.5 free). Synergy is 2.0–3.4% in every set (upper 95%
limit 5.1%): rare, not absent.

k-mutation curve $\mathbb E[d_k]$ from optima (Kondrashov curvature; $\log w=-d/s$). It is
concave for random and $\mu=0.05$ optima (mean second difference over $k\le10$: −0.004 and
−0.008) and linear within noise for evolved $\mu\ge0.5$ optima ($\lvert\Delta^2\rvert<5\times10^{-4}$).

**Proposition 9 (ceiling epistasis) [R].** If $x$, $y$ and $xy$ all send $g$ to the silent
state, then $e_{xy}=-(\lvert T\rvert-d_0)<0$. If $x$ and $y$ each close a different on-target
gene, and the remaining genes still satisfy the support condition of Prop. 5 (or of
Theorem 7: $D(T\setminus\{i,j\})>0$), then $e_{xy}=0$.
*Proof.* Direct substitution; $d(\mathbf 0)=\lvert T\rvert$. $\square$

*Plain language.* Two harmful mutations together are almost never worse than expected. Harm
in this model is either "lose one gene", and two such losses simply add up, or "the network
shuts down", and you cannot shut down twice. Epistasis among deleterious mutations is
therefore mostly zero or antagonistic at $p=1$; synergy is rare (2–3% of harmful pairs, from cases
Prop. 9 does not cover). Mutations that are each
harmless rarely become harmful together (≤0.4% of pairs, ≤0.02% in evolved networks).

**Fitness-function epistasis.** With $p\ne1$, $\log w=-d^p/s$. Two independent single-gene
losses at $d_0=0$ give $\varepsilon=-(2^p-2)/s$: synergistic iff $p>1$ (default $p=2$:
$-2/s=-0.4$), antagonistic iff $p<1$ (legacy $p=0.5$). **In evonet, strong synergy comes from
the fitness function; the network itself gives only rare synergy (2–3%)** [R, given Prop. 9 and the data].

### 3.6 Recombination [N, `netdyn_recomb.py`, exact over all $2^{10}$ masks / 9 breakpoints]

**Table 3.** Pairs of $d=0$ parents (300 pairs per condition).

| condition | within pop: P(same $d$), free / xo | load, free | P(silent rec.) | between pops: P(same $d$) free | activator frac (on-target) |
|---|---|---|---|---|---|
| random $d=0$ pairs | .729 / .759 | 13.8% | .138 | – | .5 |
| $\mu$=.05 clonal | .867 / .881 | 4.9% | .030 | .686 | .74 |
| $\mu$=.5 clonal | .962 / .954 | 1.7% | .014 | .935 | .83 |
| $\mu$=2 clonal | .947 / .947 | 2.4% | .022 | .957 | .88 |
| $\mu$=.5 free | .997 / .995 | 0.07% | .0002 | .994 | .97 |
| $\mu$=.5 crossover | .994 / .993 | 0.18% | .0009 | .992 | .96 |

Within-population parents differ at 9–10 of 10 genes and at 46–91 of 200 bits. This is the
neutral-saturation level (§3.7), so parental similarity varies little within a population.
Where it does vary, P(same $d$) falls with the number of genes that differ (1.000, .997,
.994, .966 for 7, 8, 9, 10). Free and crossover modes differ by under 1%.

**Proposition 10 (recombination-proof class) [R].** Suppose both parents have (i)
$\sigma\equiv+1$, (ii) $c=\mathbf 1_T$, and (iii) every on-target gene self-activating
($a_i\wedge m_i\ne0$). Then every recombinant, under any mask, has $d=0$.
*Proof.* (i)–(iii) are properties of single genes, and genes are inherited whole, so the
recombinant satisfies them. By Prop. 5 its attractor is the set reachable from cycles of $G$.
Every $i\in T$ has a self-loop; closed genes have no in-edges. $\square$

**Sign-mixing / re-randomisation theory [C/H].** By Theorem 7, the recombinant's phenotype
depends mainly on its $(c,\sigma)$. Within-population binding bits are near-random
(overlaps $\lvert a_i\wedge m_j\rvert$ average 2.30–2.36, against 2.25 for random bits; self
overlaps are not enriched). Failure is therefore controlled by $r$, the number of on-target
repressors in the recombinant. The annealed failure probability, with $c=\mathbf 1_T$ and
binding bits redrawn at random, is 0.014, 0.055, 0.41, 0.93, 1.00 for $r=0..4$. Observed
(clonal $\mu=0.5$): 0.000, 0.007, 0.11 for $r=0,1,2$; at $\mu=0.05$, 0.46 for $r=3$. The
annealed theory is an upper bound, 3–4× too high, because pairs from the same parent stay
co-adapted, but it gets the threshold at $r=2$ right. Recombination load ≈
$\sum_r\Pr(r_\text{rec})F(r)\times0.7$: silent recombinants account for most of it.

*Plain language.* Shuffling genes between two well-adapted networks mostly works. It fails
when it collects too many repressors among the genes that should be on, which tips the
activator–repressor balance. Populations that recombine purge repressors (97% activators),
after which recombination is almost harmless (0.1% load). Asexual populations keep about one
repressor per network and pay 2–5% when their genotypes are recombined.

### 3.7 Population-genetic consequences

**(a) Haldane–Muller / Kimura–Maruyama [C].** For an asexual population, deterministic, with
the optimal class maintained: $\bar w=e^{-\mu P_\text{del}}$ and
$\Pr(d=0)=\exp\{-\mu\sum_k P(\Delta d=k)/s_k\}$, with $s_k=1-e^{-k/5}$. Errors are
$O(\mu^2P_\text{del}^2)$ plus back-mutation. With the exact DFE of Table 2 (generations
3000–5000):

| | $\bar w$ pred / obs | $\Pr(d=0)$ pred / obs |
|---|---|---|
| $\mu=0.5$ clonal | 0.9961 / 0.9958 | 0.980 / 0.979 |
| $\mu=2$ clonal | 0.9843 / 0.9841 | 0.926 / 0.926 |
| $\mu=2$ free | 0.9865 / 0.9857 | – / 0.933 |

**(b) New test of the control-bit floor** (`netdyn_loadtest.py`; 60 new runs, $N=1000$, 6000
generations; observed $-\ln\bar w/\mu$ over generations 3000–6000). Prediction:
$\approx p_c/2+\beta_b$, with $\beta_b\approx0.001$–$0.005$.

| $p_c$ | 0.002 | 0.01 | 0.05 | 0.2 |
|---|---|---|---|---|
| floor $p_c/2$ | .001 | .005 | .025 | .100 |
| obs, $\mu$=0.5 clonal / free | .0041 / .0022 | .0090 / .0074 | .0353 / .0334 | .125 / .122 |
| obs, $\mu$=2 clonal / free | .0023 / .0020 | .0078 / .0073 | .0332 / .0322 | .117 / .115 |

The load tracks $p_c$ over two orders of magnitude, with $\beta_b$ a few $\times10^{-3}$. The bits
dependence at $p_c=0.01$, $\mu=2$: $-\ln\bar w/\mu=$ 0.021 (bits 5), 0.0078 (bits 10), 0.0065
(bits 20), and the binding part of $P_\text{del}$ is 0.026 / 0.005 / 0.001. The binding part
shrinks with $B$, as Theorem 7 predicts.

**(c) Regime at default parameters ($N=1000$, $\mu=0.005$–2, $s=5$, $p=1$).**
* *Strong selection.* The smallest deleterious effect is $s_1=0.18$ ($Ns_1=181$). There is
  no drift barrier for phenotype: deleterious alleles are purged, $d=0$ holds 93–99.9%.
* *No error threshold in range.* At evolved robustness $\mu P_\text{del}/s_1\approx0.04\mu$,
  so the optimal class is kept up to $\mu\sim20$. At $p_c=0.2$, $\mu=2$ the optimum falls to
  33% (Table (b) runs).
* *Polymorphic at neutral sites.* Binding bits are effectively neutral loci. The two-allele
  coalescent gives $H=2Nu/(1+4Nu)$ with $u=\mu(1-p_c)/(2nB)$. Predicted vs observed mean
  pairwise differences at the 180 binding bits: 47.1/45.6–46.0 ($\mu$=.05), 82.5/82.1–82.7
  ($\mu$=.5), 88.0/87.9–88.1 ($\mu$=2) [N, `netdyn_misc.py`].
* *Quasispecies ("survival of the flattest") is first order in $\mu$.* Two equally fit
  genotypes with deleterious fractions $P_1,P_2$ have clone growth rates $e^{-\mu P_i}$, so
  $\sigma_\text{rob}\approx\mu\,\Delta P_\text{del}$. Between macro-states this is up to
  $\mu\times0.04$–0.15 ($k=1\to0$: 0.13). It is effective when $N\mu\Delta P\gg1$ and the
  transition is mutation-accessible. *Prediction, observed:* at $\mu=0.05$ (clonal), 7 of 10
  replicates reached the closed-off phase ($\nu\approx0.99$) by generation 5000 and 3 did
  not ($\nu=0.84$–0.89, with open off-target genes). The estimated waiting time,
  $[N\cdot\mu p_c/(2n)\cdot2\sigma_\text{rob}]^{-1}\approx4000$ generations, is comparable to
  the run length. At $\mu=0.5$ it is ≈40 generations, and all replicates are robust.
* *Recombination.* Synergy is rare (§3.5, 2–3% of harmful pairs), so the Kondrashov deterministic
  mutational advantage of sex is absent at $p=1$. The direct recombination load is positive
  (1.7–4.9% for clonally evolved genotypes). Recombination still raises robustness: an
  individual whose recombinants fail at rate $\rho$ loses about $0.7\,r\rho$ per generation
  ($\approx0.01$ at $r=0.5$, $\rho=0.03$; $N\sigma\approx10$ at any $\mu$). This purges
  on-target repressors, and fewer repressors also lower $P_\text{del}$ (sign flips become
  neutral: 0.97 vs 0.85). Net effect at $\mu=2$: $\bar w$ is 0.9857 (free) vs 0.9841
  (clonal).

---

## 4. Predictions (falsifiable)

*Simulator* (README columns):
* **P-N1** `null_neutral` → 0.957 and `null_worse` → 0.043 for optimal individuals: the
  uniform measure on $N_0$, i.e. random genotypes conditioned on $d=0$. Grid observation:
  0.956–0.958 and 0.042–0.044 in all conditions. **Confirmed.** For other $(n,b,$target$)$,
  compute from conditioned random genotypes.
* **P-L1** At equilibrium, $-\ln(\texttt{mean\_fitness})/\mu\approx p_c/2+\beta_b$. Without
  recombination $\texttt{frac\_optimal}\approx e^{-0.04\mu}$ at $p_c=0.01$, $b=10$.
  Confirmed (§3.7b).
* **P-L2** As $p_c\to0$ the load floor disappears, but adaptation then requires binding
  solutions (open-repressed), which give a higher $\beta_b$ (`netdyn_loadtest.py`,
  $p_c=0.002$, clonal: 0.0041).
* **P-E1** `-p 2` instead of `-p 1` introduces synergistic epistasis $-2/s$ per pair of
  single-gene losses. Recombinant fitness advantages (draft Result 1d mechanism) should
  appear at $p=2$ and not at $p=1$.
* **P-R1** `recomb_fitness_ratio` ≈ 0.98 in clonally evolved populations when recombination
  is switched on (`-switch`-style test), rising to ≈0.999 after ~$10^3$ generations of sex.
  The activator fraction among on-target genes (from pop dumps) rises 0.83 → 0.97.
* **P-B1** P(binding mutation changes $d$) ≈ 0.28/(b−1) in random genotypes. At evolved
  optima the binding part of $P_\text{del}$ falls faster than $1/B$ (0.026, 0.005, 0.001 at
  $b$ = 5, 10, 20).
* **P-C1** `frac_cyclic` of random populations ≈0.08 at $b=10$, falling with $b$. In evolved
  populations ≈ 0 (≤0.3%).

*Real data:*
* **P-D1** (deep mutational scans of promoters/enhancers; Vaishnav et al. 2022): the DFE of
  regulatory variants is bimodal. Most binding-site mutations are neutral, with effects
  ∝ 1/(number of sites). A distinct class of switch-like mutations (core promoter,
  activator↔repressor) is deleterious at a rate *not* reduced by evolution.
* **P-D2** (combinatorial promoter libraries, synthetic circuits): pairs of deleterious
  regulatory mutations show antagonistic or zero epistasis in log expression-fitness. Pairs
  of individually neutral mutations are rarely deleterious (<1%).
* **P-D3** (hybrid / segregant crosses of regulatory networks): incompatibility should
  concentrate in crosses that combine repressors. Networks from sexual lineages are richer
  in positive regulation among co-expressed genes.

---

## 5. Open problems
1. The true $B$-asymptotics of the non-neutral binding fraction: crossover between the
   empirical $1/B$ law and the $e^{-cBD^2/K}$ prediction of Theorem 7; the role of tie states.
2. A finite-$n$ closed form for P(silent) and P(cycle). (An annealed chain on the number of
   active genes is possible but ignores the shared channels.)
3. Rigorous connectivity of $N_0$ at finite $B$. Exhaustive evidence covers only $L\le24$.
4. A quantitative recombination theory between the annealed bound and observation: partial
   co-adaptation of within-parent gene pairs.
5. Transient (step-1) effects of closed genes' $R2$: they explain the 36% of deleterious
   mutations at clonal optima that the attractor-margin predictor misses.
6. `-cycle mean` and partial key-gene sets ($K<n$, where Cor. 4a fails).

---

## 6. Interfaces with the other theories and with the draft

**Feeds idea 1 (neighbourhoods):** neighbour spectra (Tables 1–2); null = uniform on $N_0$
(P-N1); the macro-state partition $(k,r)$ of $N_0$ with $\nu(k,r)$ and transition rates
$\mu p_c/(2n)$ per gene; $\sigma_\text{rob}=\mu\Delta P_\text{del}$ (first order); the
explanation of the robustness-transition waiting time; connectivity of neutral sets; the
decline of the beneficial supply toward the optimum. Differences between equally fit
genotypes lie mainly in the **number** of deleterious neighbours. **Severity** differences
come from the collapse share (Δd=6 vs 1).

**Feeds idea 2 (transmission):** $T_\text{clonal}(0\to\cdot)$ = Poisson($\mu$) thinned by
Table 2; recombination failure and load (Table 3) for $\beta_r$ and $T_\text{rec}$.
Heritability of fragility: fragility is mainly a function of $(c,\sigma)$, which mutate at
rate $\mu p_c$, so clonal $\rho_c\approx1-O(\mu p_c)$. Under recombination, $D(T)$ is a sum
over genes inherited half from each parent, which gives the factor ½ assumed in draft
Result 2d.

**Relative to `theory/theory.md`:**
* *Result 0*: **supported**, with mechanism (Theorem 7, margins) and $c\approx0.28$. But its
  consequence 1 ("98% neutral by construction") must exclude control bits: the floor
  $\mu p_c/2$ is not buffered. A direct-model comparison must match $\mu p_c/2+\mu\beta_b$.
* *Result 1d's premise* ("in GRNs most double mutants of a working network fail →
  synergistic epistasis is the usual case"): **contradicted** at $p=1$. Deleterious×deleterious
  epistasis is 97–98% antagonistic or additive; random double mutants of evolved optima are
  deleterious at about twice the single rate; neutral×neutral → deleterious ≤0.4%. Synergy
  enters only through $p>1$ (P-E1). The recombination effect seen in grid §2.4 is real, but
  comes from direct selection on sign structure (recombination load), not from Kondrashov
  purging.
* *Grid §2.4 (recombination raises robustness at all $N\mu$)*: **explained** (§3.6, §3.7c).
* *Draft 3.3 conjecture* (concentration on high recombinational quality $\rho(g)$):
  **supported**; $\rho(g)$ is set mainly by $r$.
* *Results 1a/1c and 2a–2d*: no conflict. The $\mu=0.05$ bimodality (§3.7c) shows that
  equilibrium assumptions need $t\gg[N\mu p_c\sigma_\text{rob}/n]^{-1}$.

## 7. Scripts
`netdyn_core.c` (independent C core), `netdyn_lib.py` (wrapper + numpy reference),
`netdyn_check.py` (cross-checks vs simulator), `netdyn_random.py`, `netdyn_enum.py`,
`netdyn_dfe.py`, `netdyn_epistasis.py`, `netdyn_recomb.py`, `netdyn_recomb_theory.py`,
`netdyn_meanfield.py`, `netdyn_misc.py`, `netdyn_phases.py`, `netdyn_features.py`,
`netdyn_loadtest.py`. The scripts that call the simulator take the scratch build path as
argument. Scratch outputs are in `/tmp/claude-1000/s/172599738201/scratchpad/mathC/`.
