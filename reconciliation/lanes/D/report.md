> **Note (2026-12-31, operator ruling L15/L16).** This verdict was written using the per-arm-effect model as the conditional control. The operator ruled the per-arm effect not a valid control (conditioning on an arm's total contact is conditioning on the outcome under the hypothesis). Marginal (no per-arm effect) estimates are primary: six-genome flank 1.551 / 1.740 (0–100 / 100–600 kb) and four-map PHR 3.110/2.746/2.210 … 2.226/1.479/1.001. Revised verdict: association established, attribution/localization open. See REPORT.md and LEDGER L15–L16.

# Lane D — Reconciling statistical interpretations of PHR contact

**Scope.** Lane D asks what the original Mantel/Spearman and B/W statistics and the revised count-based
models estimate when they are applied to the *same* arm-pair matrices, whether arm effects/covariates
condition on a confounder or on part of the hypothesised process, how much individual arms/pairs
drive the results, and how the matched non-subtelomeric duplication control behaves once its limited
overlap is accounted for. Work is confined to `reconciliation/lanes/D/`; no `submission/` or
`response/` files were edited and no git command was run.

**Inputs and reproducibility.** Scripts are in `scripts/`, with command history in `commands.log`.
All matrices are in `tables/matrices/` (92 files; manifest `tables/matrices/manifest.tsv`). Main
table: `tables/statistics_matrix.tsv` (44 genome/config rows × 30+ statistics).
Sources: `/moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/cascade_flank/` (published 50 kb flank
matrices), `/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/flank_bridge/` (placed contacts,
windows, 50 kb bins, covariates, armsets) and
`/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/realdist/neighbours/` (reads/places). All
permutations/bootstraps use fixed seeds recorded in scripts.

## 1. Gate checks (reproduced before interpreting)

- Published 50 kb flank matrices, inter-chromosomal arm pairs: CHM13 Mantel rho **0.532968**
  (n=38 arms, 688 pairs), HG002 **0.524258** (41 arms, 803 pairs). B/W arm-level **0.054186**
  (CHM13) and **0.008147** (HG002); the haplotype-label B/W (inter-chromosomal pairs) is
  0.054186 and 0.017318 (`tables/bw_haplotype_published.tsv`).
- Exact 100 kb window, clean arms, 50 kb: CHM13 rho **0.100546** (486 pairs), HG002
  **0.159855** (517 pairs); margin ≥3: **0.110136** / **0.143344**; B/W 0.177415 / 0.558808
  (unfiltered) and 0.645401 / 0.863376 (margin 3). Every checked ladder row matches
  `flank_bridge/tables/series2_*_a3.tsv` to ≤1e-6.
- Six-genome Poisson model (`fb_pois.py` implementation): reproduced **1.120077** joint
  (0–100 kb, margin 3, main arms) and **1.845864** dissimilar; **1.146399** / **1.971684**
  (100–600 kb), matching `flank_bridge/tables/item3_combined.tsv`. The community contrast
  (exp beta) is **1.0714** (0–100 kb) and **0.9909** (100–600 kb), matching
  `data/audit_sources/contact3d/nb/{0.100,100.600}.tsv` (`com_ratio` 1.0767 / 0.9920).
- Matched-SD full-set rhos recomputed from the per-pair tables match the committed summaries
  (e.g. CHM13 Hi-C PHR 0.4564, control 0.5007; HG002 Hi-C PHR 0.5328, control 0.4839).

## 2. Same matrix, different statistics

The selected rows of `tables/statistics_matrix.tsv` (all statistics computed on the identical
arm-pair contact matrix for that row) are:

| genome / config | n arms / pairs | Mantel rho [arm boot 95%] | B/W | Poisson full joint | Poisson no arm | Poisson dissimilar |
|---|---:|---:|---:|---:|---:|---:|
| CHM13 pub50_all | 38 / 688 | 0.533 [0.365, 0.656] | 0.0542 | 56.2 | 32.1 | 16.3 |
| HG002 pub50_all | 41 / 803 | 0.524 [0.341, 0.659] | 0.0081 | 57.1 | 54.7 | 76.2 |
| CHM13 exclean_all | 32 / 486 | 0.101 [−0.057, 0.243] | 0.177 | 2.48 | 1.86 | 0.27 |
| HG002 exclean_all | 33 / 517 | 0.160 [−0.033, 0.332] | 0.559 | 1.40 | 1.59 | 1.66 |
| CHM13 exclean_m3 | 32 / 486 | 0.110 [−0.054, 0.265] | 0.645 | 0.85 | 1.09 | 0.63 |
| HG002 exclean_m3 | 33 / 517 | 0.143 [−0.017, 0.302] | 0.863 | 1.19 | 1.56 | 2.39 |
| six genomes, count 0–100 kb m3 | 41 / 3010 rows | pooled 0.234; mean of six 0.195 | 0.740 | 1.110 | 1.551 | 1.725 |
| six genomes, count 100–600 kb m3 | 41 / 3010 rows | pooled 0.215; mean of six 0.208 | 0.820 | 1.138 | 1.740 | 1.885 |

(`Poisson full joint` uses per-arm effects, full covariates and top/third classes; `no arm` drops
the per-arm effects but keeps covariates; `dissimilar` fits arm effects/covariates on lower-half
pairs only and reports observed/predicted top contacts. n pairs is the arm-pair universe; for the
six-genome rows it is 6 genomes × 517 arm pairs less missing combinations = 3010 rows.)

### 2.1 Mantel/Spearman

Mantel/Spearman estimates the monotone rank association between similarity and contact across
**all** inter-chromosomal arm pairs. It is not a conditional effect and is very sensitive to the
matrix universe and to weight normalisation:

- The published 50 kb-bin values are real properties of the published matrices, but those bins
  include PHR-side sequence and all arms (including the acrocentric short arms). Restricting to
  the exact 100 kb window drops CHM13 from 0.533 to 0.202 and HG002 from 0.524 to 0.342; excluding
  arms whose 100 kb flank is PHR sequence gives 0.101 / 0.160; margin≥3 gives 0.110 / 0.143.
  Thus the large original values are mostly a property of which sequence and arms enter the
  matrix, not of the Mantel algorithm.
- On clean arms, the full `whole-genome` weighted exact-window Mantel reported by the bridge
  (mean of six genomes 0.176 at 0–100 kb margin 3, 0.199 at 100–600 kb) is weak-to-moderate.
  On our raw count rows (different normalisation) the mean of six is 0.195/0.208 and the pooled
  rho is 0.234/0.215 (`tables/six_matrix_stats.tsv`); the difference is contact weighting, not
  pair universe.
- Arm-bootstrap and chromosome-block-bootstrap intervals on clean matrices include zero
  (e.g. CHM13 margin 3: arm [−0.054, 0.265], chromosome [−0.036, 0.259]; HG002: [−0.017, 0.302]
  and [−0.022, 0.316]). The chromosome bootstrap is not materially wider than the arm bootstrap.
- Permuting similarity labels **within arm kinds** (acrocentric p, X/Y p, X/Y q, autosome p,
  auto q) raises the Mantel null median to 0.036 (CHM13 margin 3) / 0.024 (HG002) and gives
  p=0.130 / 0.067, versus unrestricted arm permutation p=0.035 / 0.034. Thus preserving arm-type
  composition weakens the evidence: the observed rho is separated by only ~0.08–0.10 from a
  null that keeps arm-kind structure.

### 2.2 B/W

B/W is the ratio of mean contact between communities to mean contact within communities. It is
not a monotone similarity statistic: it depends on community sizes, the number of arms per
community, matrix aggregation level and arm contact propensities. Demonstrations on the same data:

- In the original **published** matrices, B/W is extreme (CHM13 0.054, HG002 0.008 arm-level;
  HG002 haplotype-label inter 0.0173, all pairs 0.0020) because the matrices include PHR-overlap
  bins and, at haplotype-label level, homolog/within-arm cells. Collapsing to arms changes HG002
  from 0.0173 to 0.0081; the published value is therefore aggregation-dependent.
- In exact clean arms, B/W rises from 0.177 / 0.559 (unfiltered) to 0.645 / 0.863 after margin 3.
  Community permutation p is 0.066 (CHM13) and 0.207 (HG002) at margin 3; the within-community
  contrast is weak and uncertain.
- On six-genome count rows (same rows as the Poisson model), pooled B/W is 0.740 (0–100 kb) and
  0.820 (100–600 kb). Adding per-arm effects and covariates in the Poisson model reduces the
  community indicator to exp(beta) = **1.071** (0–100 kb) and **0.991** (100–600 kb) (matching
  the independent `contact_certain_ratio.py` flank output: `com_ratio` 1.077, p 0.42; 0.992, p
  0.92). Most of raw B/W is explained by arm-level contact propensity; the residual community
  effect is small and heterogeneous across genomes (single-genome same-community indicator exp(beta) after arm effects/covariates
  ranges 1.23–1.45 for clean margin 3, vs raw within/between ratios 1.16–1.55).

### 2.3 Poisson count/density model — what the "revised" ratio estimates

The revised flank model is a Poisson log-linear model for arm-pair contact with per-genome
intercepts, exposure offset log(NH_i·NH_j) for count matrices (or none for balanced density
matrices), similarity-class indicators (top quarter, third quarter vs lower half), optional
per-arm effects and covariates (same arm suffix, |log chromosome-size ratio|, acrocentric/XY arm
counts, |log PHR-length difference|, and absolute differences of compartment, Alu and L1; the
original `fb_pois.py` computes same-suffix and size ratio in `cv` but its design uses only
`cv[2:]`, i.e. only the three covariate differences). The model uses the same rows as the
six-genome count matrices; the decomposition (margin 3, main arms) is:

| model | 0–100 kb | 100–600 kb |
|---|---:|---:|
| similarity classes only (no arm effects, no covariates) | 1.697 | 1.896 |
| covariates only (full covariates, no arm effects) | 1.551 | 1.740 |
| per-arm effects only (no covariates) | 1.139 | 1.165 |
| **per-arm effects + fb-poisson covariates (as written)** | **1.120** | **1.146** |
| per-arm effects + full covariates | 1.110 | 1.138 |
| dissimilar baseline (arm effects/covariates from lower half) | 1.725 (fb 1.846) | 1.885 (fb 1.972) |
| community indicator on top of arm effects + covariates | 1.071 | 0.991 |

So per-arm effects, not the measured covariates, account for most of the difference between the
1.55–1.70 uncorrected class ratio and the ~1.11–1.14 conditional ratio. The same-suffix/size/PHR
covariates omitted by `fb_pois.py` change the ratio by ≤0.01 (1.120→1.110; 1.146→1.138), so that
coding omission is a description/implementation discrepancy, not the explanation of the revision.

### 2.4 Continuous similarity vs categorical classes

At the same six-genome rows (margin 3, main arms):

- Joint full model, categorical top vs lower: **1.110** (0–100 kb), **1.138** (100–600 kb);
  third-quarter vs lower is nearly identical: **1.099** / **1.118**. The top quarter is not a
  special threshold: third and top are essentially the same elevation.
- Continuous linear similarity: **1.033 per 0.1 similarity** (0–100 kb) and **1.013 per 0.1**
  (100–600 kb); top-vs-lower at their mean similarity, **1.080** / **1.031**. On shared-sequence
  pairs only (S>0), continuous per 0.1 is 1.034 / 1.013 and top-class ratio is 1.143 / 1.093.
- Binned model coefficients vs the lower half (0–100 kb): q50–q75 1.089, q75–q90 1.057,
  q90–q95 1.182, q95–q99 1.301, q99+ 1.195 (n=24 in q99+); 100–600 kb: 1.128, 1.063, 1.133,
  1.180, 1.023. Crude densities per exposure are non-monotone (0–100 kb: 0.744 low, 1.107 third,
  1.247 top; 100–600 kb: 8.65, 14.30, 16.20) because arm composition and exposure vary by class.
- Single-genome clean margin 3: CHM13 categorical top 0.845, continuous per 0.1 1.110,
  top-vs-low at mean 1.276; HG002 top 1.188, continuous 1.058, top-vs-low 1.141. The single-
  genome estimates are noisy because only 32–33 arms and 149–153 non-zero pairs (CHM13) or
  347–349 (HG002) inform 42 parameters.
- The discrepancy between the earlier "continuous 1.014" and categorical "1.120" is therefore
  not a contradiction: a single linear slope averages a weak low-similarity trend and a noisy
  upper tail; the categorical estimate averages q75+ pairs, and third and top are both ~1.1.
  A weak nonlinear/threshold model cannot be identified with 41 arms.

## 3. Arm effects and covariates: confounder or conditioning away the signal?

**What per-arm effects absorb.** Per-arm effects are node contact propensities. In the six-
genome model their correlation with arm total degree is ρ≈0.90 (0–100 kb) and 0.93 (100–600 kb).
Arm degree itself is strongly correlated with similarity exposure: across the 33 arms with
contacts, Spearman ρ(degree, number of top-similar partners) = **0.619** (0–100) / **0.639**
(100–600), and ρ(degree, sum of similarity to partners) = **0.680** / **0.679**. Joint arm
effects correlate positively with the number of top-similar partners (0.171 / 0.241 full
covariates; 0.219 / 0.216 fb covariates) and sum similarity (0.270 / 0.307). The dissimilar fit's
arm effects correlate negatively with the number of top partners (−0.289 / −0.200). Joint and
dissimilar arm effects have Pearson correlation 0.682 / 0.756 (Spearman 0.604 / 0.449 for single
genomes). Arm effects also correlate with Alu/L1 and compartment in single-genome fits (e.g.
CHM13 exclean margin 3: ρ(Alu)=0.51, ρ(L1)=−0.57, ρ(compartment)=0.38), so they combine real
sequence/technical covariates with contact propensity.

**Covariate sequence** (`tables/covariate_sequence.tsv`; partial Mantel and no-arm Poisson top
coefficient on the same rows):

| adjustment | CHM13 exclean_m3 partial Mantel / Poisson top | HG002 exclean_m3 partial Mantel / Poisson top |
|---|---:|---:|
| none | 0.110 / 1.269 | 0.143 / 1.471 |
| arm type (suffix, acro, XY) | 0.080 / 1.128 | 0.127 / 1.434 |
| + size/PHR length | 0.066 / 0.996 | 0.114 / 1.352 |
| + paper covariates incl. contact propensity | 0.041 / 0.873 | 0.086 / 1.204 |
| + compartment/Alu/L1 sums and diffs | 0.042 / 0.865 | 0.104 / 1.253 |
| + same-matrix leave-one-pair-out propensity | 0.043 / 1.013 | 0.062 / 1.312 |
| + donor propensity from exclean_all | 0.050 / 1.108 | 0.090 / 1.486 |
| + donor propensity from pub50_all | 0.041 / 0.984 | 0.084 / 1.415 |

Adding compartment/Alu/L1 to the paper covariates does not explain the association. Arm type and
size/PHR length reduce the no-arm ratio modestly; fitting per-arm effects reduces it much more.
When contact propensity is computed from the *same* matrix (even leaving the pair's own contact
out), the no-arm top coefficient collapses to ~1.0 (CHM13) / 1.31 (HG002) for margin 3 and to
~1.01 / 1.01 for all-arm margin 3. A propensity computed from a different matrix (`exclean_all`)
attenuates much less (1.11 / 1.49); a donor from the published matrix nearly removes CHM13 (0.98)
but not HG002 (1.41). This pattern shows that same-matrix propensity conditioning is partly
endogenous (the node sum is built from pairs that share the similarity structure), so it cannot
be treated as an independent confounder control; cross-matrix propensity gives partial but not
uniform attenuation.

**Joint vs dissimilar are different estimands, not two estimates of the same quantity.** The
joint model conditions on each arm's total contact (propensity), whereas the dissimilar fit
estimates arm propensities from the lowest-similarity half only. Because arms whose contacts are
concentrated on similar partners (e.g. chr9_q, chr16_q; see
`tables/six_poisson_arm_effects.tsv`) have low lower-half contact, their dissimilar propensity
is driven down and the top ratio rises to 1.85/1.97. Bias simulations in the flank bridge show
both estimators recover a planted ratio under their respective generative model, so the data
alone do not choose between them; the choice is whether one regards arm contact propensity as a
confounder that must be conditioned on or as a mediator/part of the similarity-driven process.
The joint model is the more conservative pair-level estimand under the assumption that arm
propensity is fully confounded; the dissimilar model assumes the lower half identifies arm
propensity without contamination by similarity.

**Exposure offsets and distance classes.** For count matrices, switching the exposure offset from
log(NH_i·NH_j) to none changes the six-genome top ratio by <0.001 (1.1101 vs 1.1101; 1.1380 vs
1.1380); for weighted density matrices changing offset from none to log(NH_i·NH_j) also changes
<0.01. Adding 15 distance-from-PHR class fixed effects on contact-level rows (5 distance bins per
mate, full 45,150-row grid per window, 3010 arm pairs × 15 classes) changes the top ratio from
1.110119 to 1.110119 (0–100 kb) and 1.138027 to 1.138027 (100–600 kb), while the fitted distance
class effects vary (0.55–1.67 and 0.58–1.81). Thus distance composition and arm-pair number offset
do not confound the similarity ratio.

**Cross-fitted arm propensity.** To test whether the residual similarity effect is only
in-sample overfitting of 32–41 arm effects, we fitted no-class propensity models (arm effects +
covariates) on a random half of arm pairs and estimated top/third coefficients on held-out pairs
with training propensities fixed as offset (100 splits; `tables/crossfit_summary.tsv`):

| dataset | held-out top median [95%] | held-out third median [95%] |
|---|---:|---:|
| CHM13 pub50_all | 15.4 [4.5, 50.9] | 1.78 [0.36, 7.69] |
| HG002 pub50_all | 29.1 [2.7, 118.9] | 2.35 [0.67, 11.16] |
| CHM13 exclean_m3 | 0.95 [0.50, 1.86] | 0.95 [0.58, 1.71] |
| HG002 exclean_m3 | 1.08 [0.67, 1.73] | 1.07 [0.70, 1.51] |
| six genomes 0–100 kb | 1.046 [0.909, 1.246] | 1.060 [0.938, 1.216] |
| six genomes 100–600 kb | 1.090 [0.958, 1.242] | 1.100 [0.971, 1.219] |

The original 50 kb-bin association survives cross-fitting overwhelmingly; the clean-flank ratios
shrink to 1.05–1.09 in the six-genome model (CIs include 1) and to ~0.95 on CHM13. This is the
strongest statistical evidence that the clean-flank signal is largely, though not completely,
between-arm clustering that a propensity model learns from other pairs.

## 4. Resampling and leverage

**Resampling.** `tables/resampling_summary.tsv` collects arm bootstrap, chromosome-block
bootstrap, arm-kind permutation, Poisson bootstrap and leave-one-out ranges. Key points:

- Mantel arm and chromosome bootstrap intervals are similar in width on clean arms (CHM13
  margin 3 [−0.054, 0.265] vs [−0.036, 0.259]; HG002 [−0.017, 0.302] vs [−0.022, 0.316]); both
  include zero.
- Arm-kind permutation p for clean margin 3: Mantel 0.130 (CHM13) / 0.067 (HG002); Poisson
  six-genome top ratio 0.188 (0–100 kb) / 0.099 (100–600 kb) against null medians 1.016 / 1.009
  (95% null intervals ~0.86–1.20). Unrestricted arm permutation p is 0.035 / 0.034 for Mantel and
  0.0005 for pub50_all, showing the arm-type-preserving null is materially more conservative.
- Six-genome arm-resampling bootstrap (100 draws): full joint top ratio median 1.137
  [0.885, 1.826] (0–100 kb), 1.149 [0.916, 1.832] (100–600 kb); no-arm median 1.558
  [1.037, 3.008], 1.716 [1.210, 2.941]. The published 200-draw bootstrap intervals (0.83–1.59,
  0.88–1.70) are consistent; all include 1.
- Leave-one-out on clean margin 3: Mantel rho range CHM13 0.077–0.139 (arm), 0.079–0.146
  (chromosome), 0.049–0.147 (community); HG002 0.113–0.176, 0.100–0.187, 0.095–0.210.
  Six-genome Poisson full ratio range: arm 1.037–1.218 (0–100; chr12_q to chr17_q) and
  1.056–1.221 (chr4_p to chr17_q); chromosome 1.030–1.264 / 1.049–1.253 (chr4 to chr17);
  community 1.028–1.485 / 1.056–1.415 (C4/C13 to C6). No single arm or community creates the
  pooled ratio, but individual communities can move it by ±0.4.

**Pair/arm leverage.**

- Mantel rank-covariance contributions in clean margin 3 are concentrated in a few arms:
  CHM13 chr19_p 0.35, chr16_q 0.27, chrX_q 0.22, chr10_p 0.19; HG002 chr7_q 0.26, chr16_q 0.22,
  chr9_q 0.18 (`tables/arm_leverage.tsv`). Removing chr9_q raises CHM13 Mantel rho to 0.139;
  removing chr19_p lowers it to 0.077.
- Poisson Cook's D is dominated by low-similarity positive-residual pairs. Across six genomes
  the largest residual at 0–100 kb is chr12_q–chr4_p (similarity ~8×10⁻⁶, lower class; 13–39
  contacts vs expected 1.6–4.5 in every diploid genome; Pearson residual 8.9–16.3, Cook's D up
  to 0.062); it is also the largest residual at 100–600 kb (127–347 vs 24.5–68.7). Excluding
  that pair lowers the joint six-genome top ratio from 1.110 to 1.071 (0–100) and 1.138 to 1.103
  (100–600); the fb-cov model goes 1.120→1.093 and 1.146→1.121
  (`tables/pair_exclusion_check.tsv`). Because this pair is in the *lower* similarity class,
  including it raises the estimated top/low ratio; the weak positive ratio is therefore partially
  sustained by a low-similarity high-contact pair, and removing it makes the result weaker.
- Top-class excess pairs such as chr13_q–chr1_q (similarity 0.508, top class) also appear among
  top residuals (20 contacts vs expected 3.6–5.5 in two genomes); excluding them changes the
  six-genome ratio by −0.025 (0–100) / −0.004 (100–600).
- Effective information on clean arms is much smaller than pair counts suggest: only 149/486
  (CHM13) and 348/517 (HG002) arm pairs have non-zero contact, against 32–33 arm effects + 8
  covariates + 2 classes. Single-genome Poisson bootstrap intervals are correspondingly wide
  (e.g. CHM13 margin 3 full 0.928 [0.335, 1.913], no-arm 1.167 [0.527, 2.291]; HG002 full
  1.161 [0.628, 1.983], no-arm 1.521 [0.846, 2.380]).

## 5. Matched non-subtelomeric duplications

The matched SD control is limited both in matching overlap and in contact coverage
(`tables/matched_sd_overlap.tsv`, `tables/matched_sd_balance.tsv`):

- CHM13 final33 caliper 0.25: **100 of 357** PHR SD pairs (28%) found any control (236 controls;
  distribution 25 pairs with 1, 14 with 2, 61 with 3 controls); 257 PHR pairs unmatched (their
  mean identity 0.9687 vs 0.9512 for matched PHR and 0.9504 for controls). At caliper 0.5,
  179/357 matched (498 controls).
- HG002 caliper 0.25: **215 of 734** PHR SD pairs (29%) matched to 551 controls (519 unmatched,
  identity 0.9695 vs 0.9498 matched / 0.9484 controls); at 0.5, 380/734 matched (1069 controls).
- Contact-scored overlap is smaller still. CHM13 Hi-C contact tables contain 720 PHR-pair rows
  and 5688 control rows from 39 PHR / 111 control loci; only 315 of 357 select PHR pairs and 166
  of 236 controls have a contact row, and only **70 matched PHR groups** have both their own PHR
  contact and at least one matched control contact (154 matched controls). For HG002 Hi-C the
  corresponding number of matched PHR groups is **177** (435 matched controls); for HG002 Pore-C
  it is 183 (455).
- Fair matched balance (matched PHR pairs vs their controls) is good at caliper 0.25: SMD
  identity −0.040 (CHM13) / −0.070 (HG002), log length −0.070 / −0.018, log copies −0.076 /
  +0.003. At caliper 0.5 CHM13 copies remain somewhat imbalanced (−0.168).

On the matched contact subset (`tables/matched_sd_stats.tsv`; pair bootstrap 95%):

| assay / set | matched PHR rho [95%] | matched control rho [95%] | paired PHR−control |
|---|---:|---:|---:|
| CHM13 Hi-C | 0.509 (n=70) [0.315, 0.682] | 0.681 (n=154) [0.571, 0.767] | −0.172 [−0.400, 0.030] |
| HG002 Hi-C | 0.508 (n=177) [0.390, 0.627] | 0.613 (n=435) [0.543, 0.684] | −0.105 [−0.234, 0.030] |
| HG002 Pore-C | 0.281 (n=183) [0.134, 0.416] | 0.119 (n=455) [0.024, 0.210] | +0.163 [−0.012, 0.341] |

All paired 95% intervals include zero. Point estimates preserve the previously noted assay-
dependent pattern (Hi-C negative, Pore-C positive), but the matched subset covers only ~20% of
the PHR SD pairs at contact level and truncates the high-identity tail; it cannot establish
subtelomere specificity against matched SDs. Crude top-quarter/lower contact ratios in the
matched sets are also not a clean contrast (CHM13 Hi-C PHR 9.9 vs control 24.9; HG002 Hi-C 12.5
vs 25.0; Pore-C 7.65 vs 5.59). The matched-SD contacts come from the paper's balanced cooler
pipeline (`sd_contact_correlation.py`), not the flank revision's read-level MAPQ/edit/margin
ladder; running the latter on matched SDs remains outstanding.

## 6. Practical implications and proposed wording

No p=0.05 decision rule is asserted anywhere. The data support the following statements:

- The original ~0.52–0.53 Mantel values are properties of the published 50 kb-bin matrices with
  PHR-side sequence and all arms, and are not evidence on the clean flanks.
- On clean arms, the similarity–contact association is weak in every statistic (Mantel rho
  0.10–0.16; six-genome conditional class ratio 1.11–1.14; arm bootstrap/permutation intervals
  include 1 or are wide). B/W on the clean arms is 0.65–0.86 and is substantially attenuated by arm
  effects/covariates (six-genome community exp β 1.07 at 0–100 kb, 0.99 at 100–600 kb).
- The Poisson ratio depends strongly on whether per-arm contact propensity is conditioned on
  (1.55–1.74 without arm effects vs 1.11–1.14 with), because arm propensity is correlated with
  similarity exposure (degree–top-partner rho 0.62–0.64). Both the joint and lower-half baseline
  estimators are internally calibrated under their own models; they answer different questions
  and are not robustness replicates.
- The similarity classes are not a sharp top-quarter threshold: third and top quarters have
  nearly the same adjusted coefficient (1.099 vs 1.110), and the linear similarity slope is 1.03
  per 0.1 similarity. Reports should not select the categorical cut as "the" effect without
  reporting the continuous and no-arm estimates.
- Matched non-subtelomeric SDs have limited overlap with PHR SD pairs (~28–29% of PHR pairs at
  caliper 0.25, only 70–177 matched groups with contact); current matched estimates cannot
  resolve assay-specific specificity.

A proportionate wording for the response/report is: *"We reproduced the original and revised
flank estimates on the same matrices. The original ~0.52–0.53 rank correlation reflects the
published 50 kb bins and all-arm set; on exact 100 kb windows restricted to clean arms the rank
association is weak (ρ≈0.10–0.14; arm-bootstrap intervals include zero; within-arm-kind
permutation p≈0.07–0.13). A Poisson model of contact counts with per-arm effects, full
covariates and similarity classes gives a 1.11–1.14 ratio of most-similar to lower-class
contacts on six genomes (bootstrap interval includes 1), but the ratio is 1.55–1.74 without
per-arm effects and 1.73–1.97 against a lower-half-only baseline; because arm contact propensity
is correlated with similarity exposure (degree–similar-partner ρ≈0.62), these are different
estimands, and the data cannot separate confounding by arm propensity from mediation through
it. Continuous similarity is weak (≈1.03 per 0.1); third and top similarity quarters are nearly
identical (1.10). A matched non-subtelomeric SD control currently overlaps only ~28–29% of PHR
SD pairs and ~70–177 matched groups at contact level, and its 95% intervals include zero, so it
does not yet establish specificity."*

---

## What is established

1. The original and revised flank values are exactly reproducible from the same underlying
   moosefs matrices and differ mainly because of bin-overlap/PHR sequence and arm-set choice;
   clean-arm association is weak (Mantel 0.10–0.16, six-genome Poisson 1.11–1.14).
2. On identical matrices, Mantel, B/W and Poisson estimate different things: B/W is
   aggregation/partition-dependent and largely explained by arm effects; the Poisson joint ratio
   is ~1.11–1.14, while omitting arm effects gives 1.55–1.74 and a lower-half baseline gives
   1.73–1.97.
3. Per-arm effects absorb node contact propensity (ρ with degree ≈0.90), and arm degree is
   correlated with similarity exposure (ρ≈0.62–0.68). Cross-fitted held-out ratios shrink to
   1.05–1.09 (six genomes) / ~0.95 (CHM13), while the original 50 kb association survives
   cross-fitting (15–29×).
4. Continuous similarity effects are weak (~1.03 per 0.1) and categorical third/top quarters are
   nearly equal (~1.10); there is no identifiable sharp top-quarter threshold.
5. Exposure offsets and distance-class fixed effects change the clean-flank ratio by <0.01;
   compartment/Alu/L1 covariates change it by <0.02; adding the same-type/size/PHR covariates
   omitted by the `fb_pois.py` design changes the six-genome ratio by ~0.01 (1.120→1.110) and
   single-genome estimates by up to ~0.11 on sparse clean matrices. None explains the revision.
6. Clean-arm estimates are fragile to single arms/pairs and effective sample size; e.g.
   chr12_q–chr4_p is a high-leverage low-similarity pair whose exclusion lowers the six-genome
   ratio from 1.110 to 1.071, and arm-kind permutation p is 0.10–0.19.
7. Matched-SD control coverage is severely limited: 100/357 (CHM13) and 215/734 (HG002) PHR SD
   pairs matched at caliper 0.25, only 70–183 matched groups with contact; matched balance is
   good at caliper 0.25 but matched estimates have 95% CIs crossing zero.

## What is uncertain

1. Whether the residual ~1.05–1.14 clean-flank ratio reflects a genuine pair-level similarity
   effect or arm-level propensity/community structure that remains after modelling. The joint
   model conditions on total arm contact; the lower-half baseline conditions on a different,
   potentially contaminated propensity; external donor propensities give mixed attenuation.
2. Whether B/W's residual community contrast (community-indicator exp β = 1.07 at 0–100 kb,
   0.99 at 100–600 kb) is real biological community proximity or unmodelled arm/locus effects.
3. Absolute magnitude under different contact normalisations (balanced density vs raw counts):
   six-genome mean Mantel is 0.176 on weighted contacts vs 0.195–0.208 on raw counts; Poisson
   ratios shift by ≤0.01 with covariates but single-genome estimates vary by 0.3–0.4.
4. Whether matched SD specificity differs by assay; current matched overlap (70–183 groups) is
   too small and too selected toward lower-identity PHR pairs to decide, and read-level filters
   have not been applied to matched SDs.
5. The causal interpretation of arm contact propensity: it is plausibly a mixture of mappability,
   chromosome territory/compartment, and genuine contact hubs including similar partners; the
   observed data cannot identify how much is confounder versus mediator.

## What would distinguish

1. **Independent arm propensity.** Estimate per-arm contact propensity from an orthogonal source
   (another cell type/assay, uniquely mappable sequence, or contact-free null maps) and use it as
   an offset/covariate; if the similarity ratio remains ~1.05–1.14 with that external propensity,
   arm-level mappability/territory is not the whole effect; if it collapses to 1, the residual is
   propensity-mediated.
2. **Out-of-sample prediction with held-out arms and pairs.** Our random half-pair cross-fit is a
   first step; a stronger test is to fit arm propensities with held-out arms or held-out
   chromosomes/communities and predict similarity contrasts on unseen arms/genomes, or to
   compare pairs matched on propensity/degree but different in similarity.
3. **Propensity-matched arm-pair analysis.** Match high- and low-similarity pairs on arm degree,
   arm covariates and exposure (or stratify within propensity deciles) and estimate the contact
   difference; this separates pair-level similarity from node-level propensity without relying on
   a parametric arm-effect model.
4. **Adequate matched-SD census with contact filters.** Match enough non-subtelomeric SD loci that
   the PHR and control sets overlap substantially at contact-scored level (target every PHR pair
   with ≥1 matched control, balanced on identity/length/copy number), and run the same read-level
   MAPQ/edit/margin ladder on both; only then can assay-specific specificity be tested.
5. **Prespecified reporting of both estimands and continuous/categorical shape.** Report joint and
   no-arm/dissimilar estimates, continuous slope and binned/quantile estimates with intervals;
   avoid selecting the categorical top quarter or the arm-effect model post hoc as "the" effect.
