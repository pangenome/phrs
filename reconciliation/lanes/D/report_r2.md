> **Note (2026-12-31, operator ruling L15/L16).** This verdict was written using the per-arm-effect model as the conditional control. The operator ruled the per-arm effect not a valid control (conditioning on an arm's total contact is conditioning on the outcome under the hypothesis). Marginal (no per-arm effect) estimates are primary: six-genome flank 1.551 / 1.740 (0–100 / 100–600 kb) and four-map PHR 3.110/2.746/2.210 … 2.226/1.479/1.001. Revised verdict: association established, attribution/localization open. See REPORT.md and LEDGER L15–L16.

# Lane D — round 2: similarity beyond arm propensity and placement selection

**Worker:** Lane D (round 2) · 2026-12-31 · all outputs under `reconciliation/lanes/D/`;
no `submission/` or `response/` edits; no git commands. Scripts are `scripts/r2_*.py`, tables are
`tables/r2_*.tsv`, commands are appended to `commands.log`.

**Inputs.** Six-genome flank rows (`six_genome_poisson.py` places/clean-arm/margin-3 rows, fixed
final33 similarity); A's common rows built from `realdist/neighbours/{G}.places.tsv.gz` (same six
genomes, clean arms, margins, three distance windows; validated against
`reconciliation/lanes/A/tables/r2_armpair_rows.tsv`); the four-map PHR tables
`certain/review/fin3/tab_genome/{porec,cifi,hg002hic,chm13}.npz` with `scripts/hic/contact_certain_ratio.py`;
and the stored planted-contact calibrations `data/audit_sources/contact3d/ratio/{known,known0}.tsv`.
All seeds are fixed in the scripts.

## 1. Corrections made to the round-1 statistical statements

### 1.1 Eligible arms and arm kinds (corrected universe = 33 arms)

The six-genome flank model's rows only ever contain 33 arms: 41 arms in the final33 matrix minus
the 8 arms excluded as PHR-overlap/clean exclusions (`chr13_p`, `chr14_p`, `chr15_p`, `chr21_p`,
`chr22_p`, `chrX_p`, `chrY_p`, `chrY_q`). Round-1 diagnostics and resampling used 41 labels and
included those 8 zero-degree/zero-exposure arms, and `arm_effects_and_covariates.py` took `kind`
from CHM13 metadata only, leaving `chr6_p` and the Y arms without kinds.

Corrected on the 33-arm eligible universe (`tables/r2_arm_diagnostics.tsv`, `r2_eligible_arms.tsv`):

| quantity | 0–100 kb Spearman | 100–600 kb Spearman |
|---|---:|---:|
| degree vs n top-partner rows | **0.301** (Pearson 0.332) | **0.342** (0.367) |
| degree vs summed similarity | **0.390** (0.377) | **0.388** (0.366) |
| joint arm effect vs degree | **0.903** (0.881) | **0.926** (0.895) |
| fb-covariate joint effect vs degree | 0.927 | 0.910 |
| dissimilar arm effect vs degree | 0.618 | 0.642 |
| joint vs dissimilar arm effect | ρ 0.695 / r 0.688 | ρ 0.691 / r 0.776 |

The previous 0.619/0.639 and 0.680/0.679 were the 41-row (zero-exposure-included) values. The
fitted-effect vs degree ~0.90 relation stands. Kinds were re-derived from arm names (all 41 arms
available in HG002 metadata): eligible kinds are `auto_p` 14, `auto_q` 18, `sex_q` 1 (`chrX_q`);
`chr6_p` is `auto_p` and the excluded Y arms are not in the eligible universe. Restricting the
design universe to the 33 eligible arms leaves the point estimates unchanged (full joint top
1.110117 / 1.138037, third 1.099418 / 1.118401, no-arm 1.550730 / 1.740190, dissimilar
1.725151 / 1.884685 for 0–100 / 100–600 kb), so the correction changes uncertainty and diagnostics,
not the fitted ratios.

### 1.2 Arm/chromosome-resampled uncertainty and contrasts on the actual universe

`tables/r2_resampling_eligible.tsv` (200 arm-bootstrap and 200 chromosome-block-bootstrap draws on
the 33 eligible arms; frequency weights `c_a·c_b`; 200 within-kind permutations; full table has all
windows):

| quantity (observed) | arm bootstrap 95% | chromosome bootstrap 95% |
|---|---:|---:|
| 0–100 kb full top ratio 1.110 | [0.822, 1.719] | [0.870, 1.662] |
| 0–100 kb full third ratio 1.099 | [0.900, 1.352] | [0.876, 1.362] |
| 0–100 kb no-arm top ratio 1.551 | [1.023, 2.538] | [0.972, 2.689] |
| 0–100 kb log(full/no-arm) −0.334 | [−0.848, 0.263] | [−0.825, 0.347] |
| 100–600 kb full top ratio 1.138 | [0.889, 1.606] | [0.892, 1.742] |
| 100–600 kb no-arm top ratio 1.740 | [1.134, 2.849] | [1.032, 2.998] |
| 100–600 kb log(full/no-arm) −0.425 | [−0.902, 0.260] | [−1.014, 0.194] |

The arm-level conditional-versus-marginal attenuation (log contrast) is itself unresolved: its
intervals include zero in both windows. Top versus third class is nearly identical (observed
log(1.110/1.099)=+0.010, arm CI [−0.228, 0.347] at 0–100 kb). Within-kind permutation of similarity
labels over the 33 eligible arms gives null median 0.995 (0–100 kb; 95% 0.826–1.179, p=0.144) and
0.992 (100–600 kb; 0.874–1.187, p=0.070), versus the previous 41-label p-values 0.188/0.099. The
lower-half dissimilar baseline has a point estimate of 1.725/1.885 but its arm-bootstrap
distribution is extremely unstable (0–100 kb median 0.860, 95% [~0, 3.015]; 100–600 kb median 1.645,
[0.152, 2.971]), because the lower-half arm effects extrapolate to top-class pairs with near-zero
denominators in some resamples. That baseline should not be read as a robust alternative interval.

### 1.3 Cross-validation grouped by biological arm pair

`tables/r2_crossfit_grouped.tsv` / `r2_crossfit_grouped_draws.tsv`. The six-genome rows contain
517 unique biological arm pairs (3010 genome × pair rows). All rows of a biological pair are held
out together, so a pair seen in training never appears in testing in another genome.

- **5-fold biological-pair grouped held-out fit** (out-of-fold propensity offset, one class fit):
  top 0–100 kb **1.061** (arm bootstrap 95% [0.894, 1.306]; chromosome [0.882, 1.385]), third
  1.064; 100–600 kb top **1.077** ([0.881, 1.394] arm; [0.872, 1.419] chromosome), third 1.079.
- **100 random half-pair grouped splits**: top median 1.090 (2.5–97.5 split quantiles
  0.794–1.443) at 0–100 kb and 1.068 (0.838–1.481) at 100–600 kb; third 1.085 / 1.060. These
  quantiles describe split-to-split variation, not confidence intervals; repeated splits reuse the
  same data.
- The previous random half-row cross-fit gave top median 1.046 [0.909, 1.246] (0–100 kb) and
  1.090 [0.958, 1.242] (100–600 kb). Grouping by biological pair widens the split distribution but
  does not change the conclusion: out-of-fold similarity remains weakly above 1 (~1.06–1.08) with
  intervals including 1. The old narrower split quantiles understated the uncertainty.

### 1.4 Distance-class check and matched-SD correction

The round-1 distance-class fixed-effects check was invariant by construction (same 15-class grid
and additive class effects for every pair). It is replaced by an explicit distance interaction on
A's common rows (§3 below). The matched non-subtelomeric duplication result remains unresolved
(70/177 Hi-C and 183 Pore-C matched groups; paired intervals crossing zero; no equivalent
read-level filter ladder); we make no negative-specificity claim for it.

## 2. What the six-genome flank model establishes after correction

Combining §1.1–1.3 with the round-1 statistics, the conditional six-genome similarity ratio is
1.110 (0–100 kb) / 1.138 (100–600 kb); the marginal no-arm ratio is 1.551 / 1.740; the conditional-
minus-marginal log contrast is −0.334 / −0.425 (arm/chromosome CIs include zero); the within-kind
permutation p is 0.144 / 0.070; and the biologically grouped held-out ratio is 1.061 / 1.077
(arm/chromosome CIs include 1). Arm effects still track contact degree closely (ρ≈0.90), while
degree–similarity-exposure correlations on the actual 33 arms are 0.30–0.39 (not 0.62–0.68).
Bootstrap intervals, permutation p-values and grouped held-out estimates are all consistent with
the previous qualitative statement that the clean-flank conditional signal is small and not
decisively separated from arm-level clustering, but none of them supports a precise causal effect.

## 3. Distance interaction on A's common rows

`tables/r2_a_common_rows.tsv` has 9,030 rows = 3,010 eligible arm-pair rows per distance window
(0–100, 100–600, 600–1000 kb) across the six genomes, clean arms, margin ≥3, zeros included, with
counts, direction, MAPQ, margin and exposure fields. The row universe and counts match Lane A's
`r2_armpair_rows.tsv` exactly in all 9,030 rows for margin≥3 contacts (10,057 / 127,305 / 49,746),
all in-window contacts, margin≥3 same-direction and margin≥3 MAPQ≥2 (`r2_a_rows_validation.tsv`).

Per-window Poisson model (same design as the six-genome flank model: per-genome intercepts,
arm effects, full covariates, top/third similarity classes; `tables/r2_distance_interaction.tsv`,
arm and chromosome-block bootstrap 200 draws each, same resample across windows):

| window | n contacts (margin≥3) | full top ratio [arm 95%] | full third ratio | no-arm top ratio | log(full/no-arm) |
|---|---:|---:|---:|---:|---:|
| 0–100 kb | 10,057 | 1.110 [0.837, 1.719] | 1.099 [0.844, 1.397] | 1.551 [0.979, 2.676] | −0.334 [−0.806, 0.259] |
| 100–600 kb | 127,305 | 1.138 [0.858, 1.721] | 1.118 [0.825, 1.365] | 1.740 [1.042, 2.932] | −0.425 [−1.005, 0.281] |
| 600–1000 kb | 49,746 | **0.996** [0.689, 1.441] | 0.992 [0.767, 1.188] | 1.484 [0.883, 2.467] | −0.399 [−1.120, 0.247] |

Distance interaction contrasts (log ratios; positive = stronger association farther from the PHR):

- **far (600–1000) minus near (0–100)**: observed **−0.109** (ratio 0.897), arm 95%
  [−0.406, +0.077], chromosome [−0.324, +0.089];
- mid (100–600) minus near: **+0.025** (1.025), arm [−0.227, +0.200], chromosome [−0.191, +0.214];
- far minus mid: **−0.133** (0.875), arm [−0.414, +0.087], chromosome [−0.325, +0.091];
- third-class far minus near: −0.103, arm [−0.395, +0.061].

There is **no near-specific excess**. The conditional top-class ratio is slightly lower, not
higher, at 600–1000 kb, and every interaction interval includes zero. This matches Lane A's
weighted Mantel ordering (margin≥3 six-genome mean 0.176 / 0.199 / 0.117) and A's exposure-adjusted
top/low rate ratios (1.62 / 1.82 / 1.55), and our raw-row rho per genome is still positive in all
six genomes at 600–1000 kb (0.097–0.171). Composition also changes with distance: margin≥3
retention of all in-window contacts is 0.800 near, 0.932 mid and 0.947 far (and near has the
higher MAPQ=0 share documented by Lane A). Under the dialectician's rule, this pattern favors
distance-invariant/broad organization or ambiguity-specific alternatives over PHR-local physical
proximity; it does not establish that the residual is zero or purely artifactual.

## 4. Independent rebuild of the four-map PHR fit

`scripts/r2_four_map_fit.py` independently implements the `contact_certain_ratio.py` model from
`certain/review/fin3/tab_genome/*.npz` and the map metadata files: simulated true contacts form a
map-specific transfer matrix `M_m[q,p] = Σ tw·G_m[k]` (placed pair q, true pair p, true distance
class k; `tw` = 5-kb bin pairs of the true PHR pair, optionally × length/edit composition weight
when REWEIGHT=1); expected placed counts are `M_m @ exp(X_m b) + F_m` with shared similarity-class
columns, map-specific intercepts, 5 covariates and arm indicators, 21 iteratively updated distance
classes `G_m`, and `F_m` from the all-arm fit for true pairs left out by arm exclusion; ridge
1e-9 on class columns and 1e-2 on map-specific columns; nested `UNIQUE=N` keeps real and simulated
contacts with `place(k) ≥ N` (the best alternative chromosome placement needs at least N extra
edits). Molecule weights are read (1/#monomer pairs in read), contact (1) and reads
(1/#between-arm pairs in read).

**Validation.** `tables/r2_four_map_validation.tsv`: 39 stored values from
`data/audit_sources/contact3d/ratio/{main,more}.tsv` (all maps, t=3, modes 0/1/2, UNIQUE 0/1/3,
read/contact weight, REWEIGHT=1; sim/third/community ratios) reproduce to max |difference|
1.3×10⁻¹⁵; the pair counts used match the stored logs (3066/2345/1899 for modes 0/1/2 at base).

**Observed ratios** (`tables/r2_four_map_ratios.tsv`; stored jackknife intervals in brackets where
available):

| filter / weight | mode 0 (all arms) | mode 1 (no acro p) | mode 2 (also no X/Y) | third mode 0/1/2 | community mode 0/1/2 |
|---|---:|---:|---:|---:|---:|
| UNIQUE=0, read | **2.962** [1.651, 5.313] | **1.990** [1.050, 3.773] | **1.512** [0.961, 2.377] | 1.508 / 1.222 / 1.223 | 1.845 / 1.288 / 1.208 |
| UNIQUE=1, read | **1.758** [0.970, 3.189] | **1.223** [0.730, 2.049] | **0.969** [0.672, 1.399] | 1.224 / 0.988 / 0.915 | 1.929 / 1.339 / 1.295 |
| UNIQUE=3, read | **1.612** [0.377, 6.889] | **0.965** [0.226, 4.132] | **0.665** [0.176, 2.509] | 1.303 / 0.933 / 0.700 | 1.351 / 0.888 / 0.823 |
| UNIQUE=0, contact | 2.329 | 1.370 | 1.453 | 1.594 / 1.081 / 1.127 | – |
| UNIQUE=0, reads | 2.924 | 1.955 | 1.469 | 1.484 / 1.193 / 1.177 | – |
| UNIQUE=0, REWEIGHT=1 | 2.973 | 1.912 | 1.387 | 1.544 / 1.223 / 1.194 | – |
| UNIQUE=0, no sim. reassignment | 2.011 | 1.390 | 1.152 | 1.304 / 1.101 / 1.056 | – |

**Retention, molecule weights and simulated reassignment**
(`tables/r2_four_map_retention.tsv`, all maps):

| UNIQUE | real reads | real read weight | real contacts | sim contacts | sim tw | reassigned sim contacts | reassigned tw share |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 8,810 | 6,308 | 31,668 | 65,503 | 82.6M | 27,850 (42.5%) | 50.8% |
| 1 | 2,679 | 1,456 | 7,480 | 23,609 | 20.1M | 121 (0.51%) | 0.58% |
| 3 | 722 | 327 | 1,710 | 7,747 | 5.04M | 0 (0%) | 0% |

At base, **half of the simulated weight is reassigned** (placed on a different arm pair than the
true pair). Removing those reassigned simulated contacts alone lowers the ratio from 2.962→2.011
(mode 0), 1.990→1.390 (mode 1) and 1.512→1.152 (mode 2): reassigned true contacts mix similarity
classes across placed pairs and dilute the model's expected top-class counts, so including them
inflates the fitted similarity ratio. Nested UNIQUE filters remove almost all reassigned simulated
contacts as well as most real contacts (real read weight 6,308→1,456→327), and the ratio falls from
2.962 to 1.758 to 1.612 (mode 0), and from 1.512 to 0.969 to 0.665 (mode 2). Molecule weighting
matters: contact weight gives a lower base ratio (2.329) and reverses the mode-1/mode-2 order
(1.370 vs 1.453); reads-inverse-between weight is very close to read weight (2.924/1.955/1.469);
REWEIGHT=1 changes mode 0 little (2.973) and lowers modes 1–2 (1.912/1.387).

**Marginal versus conditional in the same four-map fit** (`tables/r2_four_map_marginal.tsv`):
intercept-only marginal ratios are 3.110/2.746/2.210 (UNIQUE=0 modes 0/1/2), arms-only
3.370/2.012/1.514, covariates-only 2.811/2.400/2.014, full 2.962/1.990/1.512. At UNIQUE=1 marginal
is 2.496/1.963/1.569 versus full 1.758/1.223/0.969; at UNIQUE=3 marginal 2.226/1.479/1.001 versus
full 1.612/0.965/0.665. Thus in the four-map PHR model, unlike the six-genome flank count model,
adding arm effects and covariates barely changes the base ratio; the big attenuation comes from
the contact-selection filters (uniqueness and arm exclusions), not from arm-effect adjustment. In
both models the marginal and conditional estimates answer different questions and neither
automatically identifies causation (arm effects conflate mappability, covariates and genuine
contact hubs; the PHR expectation depends on simulated reassignment and placement uniqueness).

## 5. Observed attenuation versus planted positive and neutral models

The stored `known` calibrations (`data/audit_sources/contact3d/ratio/{known,known0}.tsv`) are the
planted-ratio models of this exact PHR fit (the `contact_certain_ratio.py known` machinery, which
is also the planted positive/neutral calibration used in C's PHR work): R=1 is the neutral model
(no similarity effect planted on true pairs), R=1.5/2/3 are positive models, SD=0 or 0.3 gives
homogeneous or heterogeneous arm similarity effects. Our independent `draw_known` implementation reproduces the
stored medians exactly on five 96-draw validation cells (`tables/r2_known_validation.tsv`; max
|diff| 2.2×10⁻¹⁶, e.g. R=1 SD=0 mode 0 both 1.039109; R=1.5 SD=0 both 1.562767; R=1.5 SD=0.3 both
1.699696; R=1.5 mode 2 both 1.480844; R=3 mode 0 both 3.093401). We then re-ran the same planted
simulations on the nested UNIQUE/mode configurations (`tables/r2_known_attenuation.tsv`,
`r2_planted_vs_observed.tsv`, `r2_attenuation_summary.tsv`).

**Across arm exclusions (mode 0→1→2), UNIQUE=0 stored medians:**

| model | mode 0 | mode 1 | mode 2 | mode 0→2 log change | observed log change |
|---|---:|---:|---:|---:|---:|
| neutral R=1, SD=0 | 1.039 | 1.002 | 0.997 | −0.042 | **−0.673** |
| positive R=1.5, SD=0 | 1.563 | 1.500 | 1.481 | −0.054 | −0.673 |
| positive R=3, SD=0 | 3.093 | 2.888 | 2.870 | −0.074 | −0.673 |
| positive R=3, SD=0.3 | 3.233 | 3.119 | 3.200 | −0.010 | −0.673 |

The observed arm-exclusion attenuation is about 9–16× steeper in log terms than either the
calibrated positive or neutral models predict: a planted positive effect persists near its planted
value across modes (R=3: 3.09→2.87), whereas the real ratio halves (2.96→1.51).

**Across nested uniqueness at fixed mode (our re-run, 64 draws for SD=0, 48 for SD=0.3):**

| UNIQUE | observed mode 0/1/2 | positive R=3 SD=0 mode 0/1/2 | positive R=3 SD=0.3 | neutral R=1 SD=0 |
|---:|---:|---:|---:|---:|
| 0 | 2.962 / 1.990 / 1.512 | 3.080 / 2.870 / 2.860 | 3.208 / 3.068 / 3.075 | 1.039 / 1.011 / 1.000 |
| 1 | 1.758 / 1.223 / 0.969 | 3.014 / 3.028 / 3.087 | 3.177 / 3.185 / 3.200 | 0.972 / 0.992 / 0.989 |
| 3 | 1.612 / 0.965 / 0.665 | 4.028 / 3.599 / 3.794 | 3.889 / 3.795 / 3.798 | 0.983 / 0.924 / 0.914 |

At fixed mode 2, observed goes 1.512→0.969→0.665 from UNIQUE=0→1→3 (log −0.821), while the planted
positive R=3 model predicts 2.860→3.087→3.794 (log +0.283; interval medians stay ≥2.3) and the
neutral model predicts 1.000→0.989→0.914 (log −0.090). At fixed mode 0, observed goes
2.962→1.758→1.612 (log −0.608), positive R=3 predicts 3.080→3.014→4.028 (+0.268), neutral
1.039→0.972→0.983 (−0.056). The most attenuated observed cell (UNIQUE=1, mode 2, 0.969) lies at the
neutral median; the neutral 95% interval at UNIQUE=3, mode 2 (0.569–1.640) also covers 0.665,
though with much larger noise (planted positive R=3 interval there is 2.32–7.85).

**Reading.** Under the calibrated positive model, information loss alone (filtering real contacts
and reducing molecules/simulated weight) does not produce the observed attenuation: the planted
ratio persists, while the observed ratio collapses toward or below 1. The neutral model reproduces
the most attenuated (UNIQUE=1, mode 2) value and is compatible with the UNIQUE=3 mode-2 value
within its wide interval. This weakens a reading in which a constant positive similarity effect
survives the nested uniqueness filters as modeled. It does not prove the true effect is exactly
zero: the planted model assumes that uniqueness filtering does not itself select true pairs with a
lower similarity contrast (e.g. class-dependent uniqueness/mappability or model misspecification),
and the UNIQUE=3 estimates have broad intervals. What the comparison does establish is that the
observed attenuation is **not** the persistence predicted by the paper's own calibrated positive
model.

## What this establishes

1. **Corrected eligible-universe diagnostics.** On the 33 arms that actually enter the six-genome
   rows, degree–similarity-exposure correlations are 0.301/0.342 (top partners) and 0.390/0.388
   (summed similarity) for 0–100 / 100–600 kb, not 0.62–0.68; joint arm effects still correlate
   ~0.90 with degree. Arm kinds are corrected (chr6_p `auto_p`; Y arms excluded; one eligible
   `sex_q` arm, chrX_q), and the within-kind permutation p is 0.144/0.070 on the actual universe.
2. **Proper uncertainty changes the strength, not the direction, of the flank result.** On the
   eligible universe, arm/chromosome bootstrap intervals for the full top ratio are 1.110
   [0.82, 1.72] / 1.138 [0.89, 1.61] (200 draws), the conditional-minus-marginal log contrast is
   −0.33 / −0.42 with intervals crossing zero, and the lower-half baseline is bootstrapped-
   unstable. Biological-pair grouped held-out ratios are 1.061 [0.89, 1.31] / 1.077 [0.88, 1.39]
   (arm CI), with 100 split quantiles 0.79–1.44 / 0.84–1.48; split quantiles are not CIs.
3. **No near-specific distance excess on the same six-genome rows.** With identical rows to A
   (9,030 validated rows; margin≥3 contacts 10,057 / 127,305 / 49,746), conditional top ratios are
   1.110 / 1.138 / 0.996 for 0–100 / 100–600 / 600–1000 kb; the far-versus-near interaction is
   −0.109 log (ratio 0.897), arm CI [−0.406, +0.077]. The association is not PHR-local; raw rho
   remains positive at 600–1000 kb in all six genomes, and margin≥3 retention rises with distance.
4. **The four-map PHR fit is exactly reproducible and its nested attenuation is real.** Our
   independent rebuild matches 39 stored main/more values to 1.3×10⁻¹⁵. The ratio attenuates from
   2.962→1.758→1.612 across UNIQUE=0/1/3 at mode 0 and 1.512→0.969→0.665 at mode 2, while reads
   retained fall 8,810→2,679→722 and molecule weights 6,308→1,456→327. Molecule weighting matters:
   contact weight gives 2.329/1.370/1.453; reads-inverse-between weight is close to read weight.
5. **Simulated reassignment inflates the base PHR ratio and uniqueness removes it.** At base, 42.5%
   of simulated contacts (50.8% of simulated weight) are placed on a different arm pair than their
   true pair; dropping reassigned simulated contacts lowers the ratio from 2.962 to 2.011 (mode 0),
   1.990 to 1.390 (mode 1), 1.512 to 1.152 (mode 2). UNIQUE=1/3 reduce reassigned simulated weight
   to 0.58%/0%.
6. **Observed attenuation contradicts a persisting planted positive effect.** The planted positive
   model (R=3, validated exactly against stored `known` medians) predicts persistence across arm
   exclusions and nested uniqueness (mode 2: 2.86→~3.1→~3.8), whereas observed falls
   1.51→0.97→0.67; the neutral R=1 model stays ~1 and matches the UNIQUE=1 mode-2 value. Marginal
   and conditional estimates both remain model- and filter-dependent; neither identifies causation.

## What remains uncertain

1. **Causal status of the small conditional flank signal (~1.06–1.14).** Arm effects correlate
   ~0.90 with degree, but the degree–similarity-exposure link is 0.30–0.39 on the eligible arms;
   conditioning on arm effects and covariates reduces the marginal ratio only with an interval
   including zero. The residual could be genuine pair-level similarity, unmodelled arm/locus
   structure, or shared measurement/mappability structure. Neither the conditional nor the
   marginal estimate identifies which.
2. **What drives the steep PHR attenuation.** The planted positive model predicts persistence, so
   attenuation is not explained simply by losing molecules under the fitted model; but the model
   assumes uniqueness filtering is class-neutral. If true contacts in the top similarity class are
   preferentially non-unique (or if the simulated reassignment/distance-class calibration is
   wrong), a real positive effect could still attenuate. The current data cannot distinguish
   "positivity is removed with ambiguous contacts" from "positive model is misspecified for the
   uniqueness filter".
3. **Molecule-weighted definition dependence.** Contact weight flips the mode-1/mode-2 ordering
   (1.370 vs 1.453) and read vs reads-inverse differ modestly; no weighting is uniquely "the"
   molecule-level estimand without an external molecule count model.
4. **Residual distance and ambiguity structure.** The far-window conditional ratio is ~1.0 with a
   wide interval, raw rho stays positive in every genome at 600–1000 kb, near has higher
   margin-3 loss and MAPQ=0 share, and the far-window estimates have fewer contacts (49,746 vs
   127,305). Distance invariance vs a weak broad association is not decided by these intervals.
5. **Matched-SD specificity remains unresolved** (round-1 70/177/183 matched groups; paired
   intervals crossing zero; no read-level filter ladder) and is not used here as a negative
   specificity test.
6. **What the neutral model means biologically.** The R=1 planted model sets no similarity
   preference on true pairs but still uses the fitted arm/covariate/distance nuisance and the
   simulated contact distribution; it is a calibration benchmark, not a mechanistic null.
