# Revisiting EvoNET 2024 (draft section for the second paper)

Draft text. Numbers come from `experiments/paper2024/FINDINGS.md` (5,740 reruns of Papadadonakis et al. 2024, PeerJ
12:e17918, doi 10.7717/peerj.17918), with tables in `results/paper2024/analysis_<fig>.txt`.

## Main text

EvoNET version 2 is a rewrite of the simulator published in 2024 (Papadadonakis et al. 2024). Before using it for the
questions of this paper, we reran the main experiments of the 2024 paper with both the archived code and version 2, using
20-100 replicates per condition. The central results hold in both codes.

- **Adaptation proceeds in steps.** From the start described in the paper, populations climb through successive discrete
  fitness levels: at least three levels in 18 of 20 runs with the archived code.
- **Selection explores more networks than neutral evolution.** Populations under selection visited 6.4 times (archived code)
  and 8.5 times (version 2) as many distinct networks as neutral populations (p = 1e-7 and 8e-6).
- **Recombination never slowed adaptation.** For all four recombination patterns tested in 2024, populations with
  recombination reached high fitness at least as fast as populations without it, in both codes. Three of the eight
  comparisons were significantly faster after Bonferroni correction.
- **Evolved networks carry a lower mutational load.** This supports the robustness message of the 2024 paper. In Fig. 6 of
  that paper, populations with a gene-regulatory network kept high fitness under mutation rates at which populations
  without one did not. When both arms use the same fitness function, the difference is in load, not in speed. Without the
  network every mutation at the optimum is harmful, so mean fitness settles near e^(-mu), 0.951-0.905 for mutation rates
  0.05-0.10, and populations often never reach mean fitness 0.95 (98 of 100 capped at mu = 0.10); by a load-free criterion
  (more than half the population optimal) they get there first. With the network, mean fitness over 3,000 generations after
  reaching 0.95 stays at 0.9994-0.9996.
  Part of this difference is only genome size: mu is per genome, and the network genome has 600 sites against 10. At the
  same rate per site (mu/60, equivalent to adding 590 neutral sites), the load without a network is 0.0009-0.0017, and
  the network's (0.0004-0.0006) is still 2.3-3.2 times lower. About two-fold of that comes from selection: evolved
  networks have 0.5-0.6% harmful mutations, against 1.1-1.2% for genotypes drawn at random from the same optimum plateau
  (neutral-walk null) and 1.7% for the matched genome without a network. At the same rate per site the population
  without a network still reaches high fitness first (730-1,080 against 1,520-2,490 generations). So the network, and
  selection on it, lower the load; they do not speed up adaptation.

Some other results of the 2024 paper depend on the initial population and on settings that the paper did not record
(Supplementary Table S_R).

## Supplementary Table S_R. Results that depend on the initial population

"Paper start": the initial population described in the 2024 paper (cis closed, trans activating). "Script start": the start
file used by the archived run scripts (open cis, repressing trans).

| 2024 result | Paper start | Script start | Note |
|---|---|---|---|
| Fig. 2: fitness rises in steps to ~0.71 in 15,000 generations | reproduced (archived code: final fitness 0.67) | no run leaves the initial fitness level | Paper settings (N 100, mu 0.005) |
| Fig. 4: expression robustness falls and partly recovers (~1 -> 0.45 -> 0.65) | flat (0.77-0.81 archived, 0.93 v2) | reproduced (0.996 -> 0.39 -> 0.60) | The fall mostly reflects leaving a start in which silent networks are trivially robust |
| Fig. 4: topological robustness falls and partly recovers (0.53 -> 0.03 -> 0.14) | falls (0.75 -> 0.40 archived); in v2 it recovers after the optimum (0.23 -> 0.40, 24/30 runs up) | falls (0.50 -> 0.015), little recovery | |
| Fig. 5: open neutral genes rise to ~4.3 of 5 and fall to ~3.9 | stay near 0 | rise to 1.4 by fitness 0.82 | In v2, open genes increase after the optimum |
| Fig. 3: 14 networks above N/2 on one plateau | 3 (archived), 6 (v2) | - | |
| Distinct networks: 17,110 vs 5,105 | ratio reproduced (above) | - | Absolute counts depend on the sampling interval, which was not recorded |
| Fig. S1: time between steps falls with mu, mostly at the first step | time falls with mu at every step (Spearman -0.87) | - | The drop is similar at every step |
| Fig. S2: intermediate recombination rate (0.15) fastest | archived: any rate faster than none, no optimum; v2: 0.15 fastest but omnibus p = 0.19 | - | |
| Fig. S3: two patterns (1100110011, 1010101010) slower with recombination | 1100110011 faster with recombination; 1010101010 no detectable difference | - | |
| Figs. S2 and S4: row-swapping recombination | slower at higher rates | - | The row-swapping implementation was revised in v2 |

Version 2 is slower per generation than the archived code at default settings. Most of this difference comes from the rate
of control-bit mutations: at the archived effective rate (0.043 instead of 0.01), version 2 climbs faster than the archived
code (time to 0.95: 898 -> 394 generations, against 1,205 -> 460).
