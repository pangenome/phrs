# Lane B — Loss of information vs removal of artifacts in the PHR contact reconciliation

**Scope.** Human Hi-C flank analysis, HG002 and CHM13, 50 kb bins (the resolution at which the
published stated flank Mantel values 0.524 HG002 / 0.533 CHM13 and the 30-Dec flank bridge were
computed). Reconstructed from the raw files named in `commands.log` and
`reconciliation/briefs/COMMON.md`. Everything here is under
`reconciliation/lanes/B/`; no manuscript, response or tracked file was edited; no git commands
were run.

**Bottom line.** **No: the large drop from the published flank Mantel (0.524–0.533) to the
exact-window clean-flank values (0.160 HG002, 0.101 CHM13) is not explained by loss of information
alone.** Exact-window selection and clean-arm exclusion reduce the similarity–contact Mantel far
more than random subsets of the same contact count / arm number would (z = −11.1 / −8.4 and
−3.3 / −4.0; percentile ≤ 0.02%). Quantitatively, random thinning at the same retained count would
explain only Δrho = 0.090 (CHM13) / 0.042 (HG002) of the L0→L1 drop (actual −0.331 / −0.183) and
≈0 of the L1→L2 drop (actual −0.101 / −0.182; random arm subsets leave rho at 0.200 / 0.339).
Those two steps remove sequence classes that carry the association: contacts with a mate on the
PHR side of the 50 kb bin overhang (PHR-side-only Mantel 0.565 CHM13, 0.520 HG002) and the
PHR-flank arms (6 CHM13 / 8 HG002 arms, carrying 79.5% / 85.7% of exact-window contacts, and
within pairs involving them 95.1% / 99.0% of normalized val in the top similarity class vs
48.2% / 41.2% for clean-clean pairs). **By contrast, once restricted to clean arms, the read-level
filters (MAPQ ≥ 2, own edits ≤ 10, overlap, copies, edit margin ≥ 0/1/2/3/9, separately or
cumulatively) change the Mantel no more than random thinning of the clean-arm contact universe at
the same retained count**, except that margins on CHM13 sit slightly *above* the thinning mean
(actual 0.110 vs 0.078 ± 0.030 at margin 3; 14.2% of draws at or above actual). The filters
preferentially lose top-similarity arm-pair contacts, but on clean arms this is offset by changed
arm-pair coverage and leaves a weak, very uncertain residual (all bootstrap 95% intervals include
0; in CHM13 after margin 3 the non-zero-only rank correlation is −0.013). Arm-pair-stratified
thinning (preserving the actual retained contact count in every arm pair) matches the actual rho
to ≤ 0.003 for every filter and both genomes, showing that the whole effect of each filter flows
through *which arm pairs retain contacts* (the similarity-selective retention profile), not
through within-arm-pair contact or weight choices.

---

## 1. Reconstructed universes and exact reproduction

The pre-filter universe is the set of HiC-Pro read pairs whose two mates fall in 50 kb bins
overlapping the 100 kb flank window of two ends on different chromosomes. For each genome the
loader (`scripts/laneB_lib.py`) reproduces `fb_series.py` exactly: same bin set, same balance
weights (`{G}_50000_bins.tsv.gz`), same `(size_i + size_j)` and haplotype-combination
normalisation, same arm sets, same class thresholds. `scripts/01_reproduce_series.py` checks every
row of the committed `series2_{G}_50000_a{0,3}.tsv`: **ALL OK** (rho, pair counts, empty arm pairs,
kept low/third/top classes identical).

| universe (50 kb) | CHM13 pairs / weighted pairs | HG002 pairs / weighted pairs |
|---|---:|---:|
| published overlapping bins, all arms (L0) | 12,562 / 12,369; 38 arms, 688 arm pairs | 29,289 / 28,656; 41 arms, 803 arm pairs |
| exact 100 kb window, all arms (L1) | 2,416 / 2,385; 688 arm pairs | 10,064 / 10,050; 803 arm pairs |
| published overlapping bins, clean arms | 7,158 / 7,009; 32 arms, 486 arm pairs | 8,682 / 8,078; 33 arms, 517 arm pairs |
| exact 100 kb window, clean arms (L2) | 516 / 489; 486 arm pairs | 1,442 / 1,435; 517 arm pairs |

A "pair" is one read pair/molecule (all read IDs are unique in `pairs_flank_*.v3.tsv.gz`);
weights are fixed at each contact's original balance-weight product and normalisation, exactly as
in the published statistic. The similarity used in the Mantel (`1 − arm_dist_matrix`) is identical
to `scripts/arm_pair_jaccard.tsv`: max abs difference 2.35 × 10⁻¹³ over all 803 arm pairs (Spearman
1.0), so "continuous Jaccard" and the Mantel similarity are the same number, not two independent
measures. Class thresholds (`tables/sim_thresholds.tsv`): CHM13 all arms sim q2 = 0.01472,
q3 = 0.08178; CHM13 clean q2 = 0.03248, q3 = 0.12793; HG002 all arms q2 = 0.01209, q3 = 0.07131;
HG002 clean q2 = 0.03282, q3 = 0.13525 (positive-similarity pairs, `fb_series.py` definition).

---

## 2. Thinning protocol

`scripts/02_thinning.py` (`tables/thinning_vs_filter.tsv`, `tables/actual_steps_summary.tsv`):

- For every step (all cumulative and single-filter rows of `series2`, armsets 0 and 3) draw
  **5,000** random subsets of whole read pairs without replacement from the pre-filter universe
  (exact-window universe for `ex_*` steps; published-bin universe for `pub_bins_all` and for the
  `pub_bins_to_exact` transition), at **n = the actual retained weighted-pair count**, keeping each
  contact's original weight and the original normalisation. Deterministic seed
  `20261231 + 1000·genome_index + 100·armset + step_index`.
- Report actual rho, the thinning mean/SD/2.5–97.5% interval, `frac_null_ge_actual` (upper-tail
  probability), `frac_null_le_actual` (percentile), `z = (actual − null mean)/null SD`; and
  separately empty arm pairs, coverage (`1 − empty/n_pairs`), arms with no contact, and
  non-zero-only rho.
- `scripts/03b_stratified_thinning.py` (`tables/thinning_stratified.tsv`) adds an **arm-pair
  stratified** null: keep the actual number of retained contacts in every arm pair and draw which
  contacts are kept uniformly within each arm pair (1,000 draws; deterministic seed
  `20261234 + 1000·genome_index + 100·armset + crc32(step) mod 997`). It also reports the
  deterministic retention-profile matrix (universe arm-pair weight × actual per-arm-pair retention
  fraction).
- `scripts/04_clean_arms.py` (`tables/clean_arm_exclusion.tsv`) handles clean-arm exclusion, which
  is an **arm-set restriction** rather than a contact filter: 5,000 random subsets of the same
  number of arms from the all-arm exact-window matrix and 5,000 random contact thinnings of the
  all-arm exact universe at the clean-arm retained count.
- `scripts/02_thinning.py` also recomputes 2,000-draw arm-resampling bootstrap intervals for every
  actual step; they agree with the committed `series2` intervals within Monte-Carlo noise (e.g.
  CHM13 clean margin 3: ours [−0.051, 0.269] vs committed [−0.053, 0.253]). No p = 0.05 decision
  rule is used below.

---

## 3. Stepwise accounting of the drop

`tables/decomposition_of_drop.tsv`, `tables/key_stages.tsv`:

| transition | CHM13 actual rho | CHM13 actual Δ | random-loss expected rho | excess vs random loss | z / tail | HG002 actual rho | HG002 actual Δ | random-loss expected rho | excess | z / tail |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| L0 published bins all arms → L1 exact window all arms | 0.533 → 0.202 | −0.331 | 0.443 ± 0.022 (thinning of pub bins to n=2,385) | −0.241 | −11.10 / 100% below | 0.524 → 0.342 | −0.183 | 0.482 ± 0.017 (n=10,050) | −0.140 | −8.36 / 100% below |
| L1 exact all arms → L2 exact clean arms | 0.202 → 0.101 | −0.101 | 0.200 ± 0.030 (random same-size arm subsets) | −0.100 | −3.33 / 99.98% below | 0.342 → 0.160 | −0.182 | 0.339 ± 0.045 (same-size arm subsets) | −0.179 | −3.98 / 100% below |
| L2 clean → L3 clean + edits≤10/noov/margin 3 | 0.101 → 0.110 | +0.010 | 0.078 ± 0.030 (thinning clean universe to n=225) | +0.032 | +1.06 / 14.2% ≥ actual | 0.160 → 0.143 | −0.017 | 0.149 ± 0.021 (n=877) | −0.006 | −0.27 / 60.5% ≥ actual |
| overall L0 → L3 | 0.533 → 0.110 | −0.423 | — | — | — | 0.524 → 0.143 | −0.381 | — | — | — |

**L0 → L1 (bin overhang).** `tables/side_class_stats.tsv` splits the published-bin universe by
mate position relative to the PHR edge (`0` = inside exact flank window, `1` = PHR side beyond the
edge, `2` = far overhang beyond 100 kb inward):

| side class | CHM13 contacts / share of normalized val / Mantel rho | HG002 contacts / share / rho |
|---|---|---|
| both mates in exact flank (0-0) | 2,385 / 13.3% / **0.202** | 10,050 / 31.8% / **0.342** |
| any PHR-side mate (at least one side 1) | 6,588 / 73.8% / **0.565** | 10,796 / 42.2% / **0.520** |
| far overhang only (no side 1, at least one side 2) | 3,396 / 12.9% / 0.117 | 7,810 / 25.9% / 0.276 |

The PHR-side subset alone reproduces the high published correlation (0.565 CHM13, matching the
bridge's 0.565) and carries most of the CHM13 normalized weight. Exact-window selection drops all
of it; a random loss of the same number of contacts from the published matrix leaves rho near 0.44
/ 0.48. This is a structural selection on sequence position, not information loss. Note that the
far-overhang class is retained by the old 50 kb bins as well and also loses contacts; random
thinning cannot mimic either because it preserves the arm-pair weight concentration of the whole
published matrix.

**L1 → L2 (PHR-flank arms).** The clean arms (CHM13: 13p,14p,15p,21p,22p,Xp; HG002: same plus
Yp,Yq) are those whose 100 kb flank is 100% PHR in the 5 Mb call (`armsets_phrflank.tsv`). They
carry 1,896 / 2,385 (79.5%) of exact-window weighted contacts in CHM13 and 8,615 / 10,050 (85.7%)
in HG002, and 42.8% / 90.9% of the normalized matrix *val*. `tables/clean_arm_composition.tsv`:
in excluded-involving pairs the top similarity class holds 95.1% (CHM13) / 99.0% (HG002) of val,
while in clean-clean pairs low/third/top val shares are 26.2/25.7/48.2% (CHM13) and
24.1/34.7/41.2% (HG002). `tables/exact_top_arm_pairs.tsv` shows a few arm pairs dominate the
all-arm exact matrix: CHM13 chr15_p–chr22_p (1,485 contacts, val 2.54×10⁻⁷), chr21_p–chr22_p (218),
chr15_p–chr21_p (167), chr10_q–chr4_q (121, clean); HG002 chr13_p–chr22_p (3,986),
chrX_p–chrY_p (2,353, val 1.61×10⁻⁶ = 55% of all exact val), chr14_p–chr15_p (840),
chr13_p–chr15_p (589), chr13_p–chr14_p (328), chr15_p–chr22_p (210), chr14_p–chr22_p (204). All
but chr10_q–chr4_q involve excluded arms. Random draws of 32/33 of the same arms keep most of
these pairs and give rho 0.200 ± 0.030 / 0.339 ± 0.045; the actual clean-arm rho is at the 0.02% /
0% lower tail. The excluded arms have lower mean pairwise similarity than the clean set on average
(the clean set is more similar than random same-size arm subsets: clean mean sim 0.0909 vs
random-subset 0.0723 ± 0.0056 CHM13; 0.0929 vs 0.0692 ± 0.0058 HG002 — clean arms are *not* a
low-similarity arm set), so this is not a simple loss of high-similarity pairs; it is the specific
concentration of high-contact, high-similarity arm pairs on the PHR-flank arms. `tables/clean_arm_leave_one_out.tsv` is consistent (excluded arms among the
largest negative leave-one-out deltas), but the collective random-arm-subset test is the primary
comparison. For reference, `clean_arm_exclusion.tsv` also gives random contact thinning of the
all-arm exact universe to the clean-arm contact count: computed on all arms the null is
0.133 ± 0.029 (CHM13) / 0.235 ± 0.028 (HG002), with actual clean rho 0.101 / 0.160 at the 13.9%
/ 0.26% lower tail; computed only on the clean arm pair set after that thinning the null is
0.065 ± 0.036 / 0.104 ± 0.036, and actual clean rho is at the 84.0% / 94.4% upper percentile
(the actual clean contacts are still somewhat concentrated in similar clean arm pairs relative to
what remains after random thinning of all-arm contacts).

---

## 4. Filter-by-filter thinning results on clean arms

`tables/thinning_vs_filter.tsv`; all 5,000-draw nulls are from the clean-arm exact-window universe
(489 weighted pairs CHM13; 1,435 HG002). `p_ge` is the fraction of random thinnings at or above the
actual rho (lower tail small = actual below thinning expectation; upper tail small = actual above).
Bootstrap intervals are 2,000 arm-resampling draws.

**CHM13 (clean arms, 486 arm pairs):**

| step | n retained | rho [95% CI] | thinning mean ± sd | p_ge | z | empty pairs actual / null mean | coverage actual / null | rho non-zero |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| exact window, all pairs | 489 | 0.1005 [−0.064, 0.250] | degenerate | — | — | 299 / — | 0.385 / — | 0.065 |
| MAPQ ≥ 2 | 283 | 0.0994 [−0.050, 0.247] | 0.0837 ± 0.0258 | 0.273 | +0.61 | 310 / 355 | 0.362 / 0.269 | 0.039 |
| own edits ≤ 10 | 431 | 0.1007 [−0.056, 0.241] | 0.0962 ± 0.0133 | 0.367 | +0.34 | 316 / 313 | 0.350 / 0.356 | 0.049 |
| + no overlapping mates | 423 | 0.1004 [−0.053, 0.244] | 0.0959 ± 0.0143 | 0.381 | +0.32 | 316 / 315 | 0.350 / 0.352 | 0.047 |
| + no copies | 423 | 0.1004 [−0.047, 0.248] | 0.0957 ± 0.0144 | 0.368 | +0.32 | 316 / 315 | 0.350 / 0.352 | 0.047 |
| + margin ≥ 0 | 423 | 0.1004 [−0.058, 0.247] | 0.0958 ± 0.0140 | 0.379 | +0.33 | 316 / 315 | 0.350 / 0.352 | 0.047 |
| + margin ≥ 1 | 240 | 0.1034 [−0.057, 0.262] | 0.0802 ± 0.0287 | 0.211 | +0.81 | 329 / 370 | 0.323 / 0.239 | 0.029 |
| + margin ≥ 2 | 229 | 0.0992 [−0.073, 0.249] | 0.0785 ± 0.0290 | 0.243 | +0.71 | 335 / 374 | 0.311 / 0.231 | 0.018 |
| + margin ≥ 3 | 225 | 0.1101 [−0.051, 0.269] | 0.0784 ± 0.0299 | 0.142 | +1.06 | 337 / 375 | 0.307 / 0.228 | −0.013 |
| + margin ≥ 9 | 185 | 0.1128 [−0.060, 0.278] | 0.0742 ± 0.0319 | 0.115 | +1.21 | 357 / 390 | 0.265 / 0.197 | −0.067 |
| MAPQ ≥ 2 + margin ≥ 3 | 220 | 0.1084 [−0.051, 0.260] | 0.0779 ± 0.0296 | 0.156 | +1.03 | 340 / 377 | 0.300 / 0.224 | −0.007 |

**HG002 (clean arms, 517 arm pairs):**

| step | n retained | rho [95% CI] | thinning mean ± sd | p_ge | z | empty pairs actual / null mean | coverage actual / null | rho non-zero |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| exact window, all pairs | 1,435 | 0.1599 [−0.036, 0.341] | degenerate | — | — | 122 / — | 0.764 / — | 0.203 |
| MAPQ ≥ 2 | 26 | 0.0308 [−0.108, 0.153] | 0.0464 ± 0.0407 | 0.644 | −0.38 | 493 / 493 | 0.046 / 0.047 | −0.252 |
| own edits ≤ 10 | 1,159 | 0.1325 [−0.037, 0.298] | 0.1542 ± 0.0140 | 0.941 | −1.55 | 145 / 147 | 0.720 / 0.715 | 0.153 |
| + no overlapping mates | 1,143 | 0.1356 [−0.041, 0.296] | 0.1537 ± 0.0144 | 0.892 | −1.26 | 146 / 149 | 0.718 / 0.712 | 0.153 |
| + no copies | 1,143 | 0.1356 [−0.031, 0.300] | 0.1540 ± 0.0146 | 0.901 | −1.26 | 146 / 149 | 0.718 / 0.712 | 0.153 |
| + margin ≥ 0 | 1,056 | 0.1303 [−0.046, 0.298] | 0.1525 ± 0.0165 | 0.908 | −1.35 | 146 / 159 | 0.718 / 0.692 | 0.142 |
| + margin ≥ 1 | 940 | 0.1355 [−0.028, 0.315] | 0.1499 ± 0.0195 | 0.775 | −0.74 | 157 / 174 | 0.696 / 0.664 | 0.117 |
| + margin ≥ 2 | 903 | 0.1420 [−0.024, 0.305] | 0.1492 ± 0.0201 | 0.639 | −0.36 | 164 / 179 | 0.683 / 0.653 | 0.125 |
| + margin ≥ 3 | 877 | 0.1433 [−0.023, 0.307] | 0.1489 ± 0.0210 | 0.605 | −0.27 | 169 / 183 | 0.673 / 0.646 | 0.119 |
| + margin ≥ 9 | 749 | 0.1148 [−0.055, 0.291] | 0.1446 ± 0.0238 | 0.896 | −1.25 | 203 / 204 | 0.607 / 0.605 | 0.091 |
| MAPQ ≥ 2 + margin ≥ 3 | 19 | 0.0457 [−0.090, 0.169] | 0.0415 ± 0.0411 | 0.466 | +0.10 | 499 / 499 | 0.035 / 0.035 | −0.265 |

Observations:

- On clean arms **every read-level step is inside or above the uniform-thinning distribution**
  (smallest upper-tail probabilities: CHM13 margin 9 `p_ge` = 0.115, CHM13 margin 3 = 0.142; HG002
  lowest is edits ≤ 10 at 0.941, i.e. 5.9% lower tail, z = −1.55; HG002 margin 3 is centred at
  p_ge = 0.605). The read-level filters do not remove a similarity association beyond random
  thinning at the same retained count.
- The HG002 edits ≤ 10 / no-overlap / margin 0 lower-tail deviations (z ≈ −1.3 to −1.6) vanish
  when arm-pair retention profile is preserved: `tables/thinning_stratified.tsv` gives actual
  0.1325 vs stratified null 0.1330 ± 0.0017 (z = −0.28) for edits ≤ 10, 0.1303 vs
  0.1300 ± 0.0021 (z = +0.14) for margin 0, and 0.1433 vs 0.1430 ± 0.0021 (z = +0.15) for margin 3.
  In fact across all steps and both genomes, the deterministic retention-profile rho is within
  ~0.001–0.003 of the actual rho; the Mantel is determined almost entirely by **which arm pairs
  retain contacts**, not by which contacts within an arm pair are retained or by their weight
  variation. (The only notable departure is the small within-pair effect for exact-window
  selection: CHM13 profile 0.2004 vs actual 0.2016.) This also shows why uniform thinning is
  misleading for highly structured contact matrices.
- **Coverage matters independently of magnitude.** On clean arms, margin filters put contacts into
  *more* arm pairs than random thinning of the same count (e.g. CHM13 margin 3: coverage 0.307 vs
  null 0.228; 337 empty pairs vs 375; HG002 0.673 vs 0.646), because the universe is concentrated in
  top-class arm pairs and the margin filter retains relatively more low/third-class contacts. The
  full-matrix Spearman including zero entries changes through this coverage pattern; for CHM13
  clean margin 3 the non-zero-only rho is −0.013, so its positive full rho 0.110 is carried by
  which pairs are non-empty rather than by graded contact strength. For HG002 clean margin 3 the
  non-zero-only rho is still 0.119 (full 0.143).
- `ex_readable` and `ex_nocopies` have essentially no effect: copies of a molecule are 0 among the
  370 CHM13 and 1,312 HG002 reads in the margin ≥ 3 candidate set (`contact_copies.py`; stderr in
  `scripts/01_reproduce.log`); mate overlap affects 8.2% of reads in the full CHM13 reads table
  and 33.7% in HG002, but in the exact clean flank window the single-filter retains 481/489
  (CHM13) and 1,411/1,435 (HG002).
- `tables/thinning_vs_filter.tsv` also contains all-arms (armset 0) nulls. There the read-level
  filters can deviate strongly from uniform thinning, and in both directions: CHM13 all-arms MAPQ
  ≥ 2 is **above** thinning (0.212 vs 0.127 ± 0.030, z = +2.80), HG002 all-arms MAPQ ≥ 2 is
  **below** (0.073 vs 0.160 ± 0.028, z = −3.08), while margins are far above thinning in both
  (CHM13 margin 3 0.207 vs 0.118 ± 0.031, z = +2.89; HG002 0.393 vs 0.206 ± 0.028, z = +6.64).
  These all-arms comparisons are dominated by the PHR-flank arms; they do not contradict the clean
  conclusions, but they are a warning that "filtered vs unfiltered" at the all-arm level is not a
  thinning comparison.

---

## 5. Retention patterns

All retention summaries are in `tables/retention_by_similarity.tsv` (sim class and Jaccard
quartiles; `stratum_type` column), `tables/retention_continuous.tsv` (per-arm-pair retention
fraction vs similarity), `tables/retention_similarity_summary.tsv` (contact-level continuous
summary), `tables/retention_by_arm.tsv`, `tables/retention_by_mappability.tsv`,
`tables/retention_by_sequence_class.tsv`, and `tables/retention_by_weight.tsv`.

### Are nearly identical PHR pairs preferentially lost?

**Yes, for margin and MAPQ filters, and for exact-window selection relative to the low-similarity
class; the strength depends strongly on arm set.** Key weight-retention ratios (top quarter / low
half of similarity, `top_low_weight_retention_ratio` in `retention_similarity_summary.tsv`):

| step | CHM13 all arms | CHM13 clean | HG002 all arms | HG002 clean |
|---|---:|---:|---:|---:|
| published → exact window | 0.24 | 0.15 | 0.75 | 0.23 |
| own edits ≤ 10 | 0.99 | 1.06 | 1.04 | 0.95 |
| no overlap | 0.94 | 1.05 | 0.45 | 0.94 |
| MAPQ ≥ 2 | 0.27 | 0.51 | 0.46 | 0.66 |
| margin ≥ 1 | 0.28 | 0.55 | 0.05 | 0.81 |
| margin ≥ 3 | 0.26 | 0.55 | 0.05 | 0.84 |
| margin ≥ 9 | 0.25 | 0.53 | 0.05 | 0.79 |

Class-resolved weight retention (from `retention_by_similarity.tsv`):

- exact window vs published bins, CHM13 clean: low 0.36, third 0.12, top 0.05; CHM13 all arms:
  low 0.45, third 0.22, top 0.11; HG002 clean: low 0.38, third 0.34, top 0.09; HG002 all arms:
  low 0.42, third 0.34, top 0.32.
- margin ≥ 3 on clean arms: CHM13 low 0.69, third 0.75, top 0.38; HG002 low 0.65, third 0.72,
  top 0.55.
- margin ≥ 3 on all arms: CHM13 low 0.66, third 0.72, top 0.17; HG002 low 0.48, third 0.65,
  top 0.02.
- own edits ≤ 10: CHM13 clean low 0.86, third 0.89, top 0.91; HG002 clean low 0.81, third 0.85,
  top 0.77.

So the margin filter is the clearest similarity-selective filter: it preferentially discards
contacts in the most-similar quarter of arm pairs, much more strongly while PHR-flank arms remain
in the universe (where the extreme top arm pairs dominate), and still 1.8×/1.2× more strongly than
the low class on clean arms (CHM13/HG002). MAPQ ≥ 2 is also top-depleted, while own edits ≤ 10,
no-overlap and no-copies are nearly similarity-neutral on clean arms.

Continuous Jaccard/similarity (`retention_similarity_summary.tsv`, contact-level point-biserial
correlation between retained indicator and similarity): exact-window selection in CHM13 has r
= +0.154 (retained mean sim 0.421 vs universe 0.362; the removed PHR-side/far classes include many
dissimilar pairs even while top-class retention is low relative to low class), HG002 −0.085
(0.472 vs 0.502); clean-arm margin 3 r = −0.453 CHM13 and −0.152 HG002 (mean sim drops from 0.246
to 0.125 and 0.134 to 0.111); edits ≤ 10 ≈ +0.06 / −0.02; MAPQ ≥ 2 −0.54 / −0.03 (but only 283 /
26 contacts in HG002). The per-arm-pair continuous correlations (`retention_continuous.tsv`) are
weaker and noisy because most arm pairs have one or few contacts; the class tables and contact-level
summary are the stable quantities.

### By arm

`tables/retention_by_arm.tsv` gives every arm × step. The dominant fact is the arm-level
concentration in `tables/exact_top_arm_pairs.tsv` and `clean_arm_composition.tsv` above: excluded
arms carry 79.5% (CHM13) / 85.7% (HG002) of exact-window contacts. In CHM13, chr15_p–chr22_p alone
contributes 1,485/2,385 contacts and chr21_p/chr15_p/chr22_p nearly the rest of the top pairs; in
HG002 chrX_p–chrY_p and chr13_p–chr22_p alone account for 6,339/10,050 contacts. No single
excluded arm explains the clean-arm drop by itself (leave-one-out |Δrho| is mostly ≤0.02–0.026 and
several clean arms also have comparable pair-set deltas); the whole excluded group does.

### By mappability, own edits and edit margin

From `tables/retention_by_mappability.tsv` (clean arms, all 489 / 1,435 exact-universe contacts):

- MAPQ ≥ 2 selects by construction all contacts with min allValidPairs MAPQ ≥ 2; retention of
  margin ≥ 3 rises steeply with MAPQ: CHM13 clean margin-3 retention is 0.014 at MAPQ 1, 0.455 at
  MAPQ 2, 0.676 at 10–19, 0.911 at ≥ 20; HG002 clean is 0.646 at MAPQ 1, 0.429 at MAPQ 2 (7
  contacts), 0.842 at 10–19 (19). MAPQ ≥ 2 in HG002 clean retains only 26/1,435 contacts (1.8%),
  while margin ≥ 3 retains 877/1,435 (61%): in HG002 Hi-C, allValidPairs MAPQ is almost binary
  (698 zeros, 711 ones, 7 twos, 19 elevens), so MAPQ ≥ 2 is nearly unusable as a retention filter.
  In CHM13 MAPQ spans a wide range (0,1,2,3–9,10–19,≥20) and MAPQ ≥ 2 retains 283/489.
- Own edits: edits ≤ 10 drops only the >10 tail; within ≤ 10, margin-3 retention is roughly flat
  in edit bins (CHM13 0.45–0.57 from 0 to 10 edits; HG002 0.74–0.78), while margin ≥ 1/3/9
  preferentially removes low-margin contacts.
- Marginal retention: `ex_edits10` and `ex_nooverlap` are near-uniform across own-edit bins; the
  margin filter is not a proxy for own edit count (margins capture ambiguity on the best *other*
  chromosome, not sequencing errors on the assigned chromosome).

### By sequence composition (PHR-side vs outside)

- Published→exact: every PHR-side and far-overhang contact is dropped (retention 0 by definition;
  `retention_by_sequence_class.tsv`), while both-flank contacts are 100% retained. Weighted shares
  and restricted Mantels are in the side-class table above.
- Within the exact window (all-arms armset 0), pair mean distance from the PHR edge (0–25, 25–50,
  50–75, 75–100 kb) has little effect on edits ≤ 10 (weight retention 0.83–0.86 CHM13,
  0.82–0.85 HG002), but margin 3 retention is highest in the 25–75 kb middle and lower at both
  edges (CHM13 0.25/0.40/0.35/0.22; HG002 0.12/0.05/0.05/0.07 by ascending distance band).
  Excluded-arm flag confirms the clean-arm effect: for armset 0 exact pairs, `both_clean` vs
  `both_excluded` margin-3 weight retention is 0.57 vs 0.00 (CHM13) and 0.64 vs 0.00 (HG002).

### By contact weight

`tables/retention_by_weight.tsv` stratifies universe contacts into ten equal-count deciles of the
per-contact matrix contribution `val`. High-weight contacts are preferentially retained by
exact-window selection and by margins/MAPQ; e.g. CHM13 clean margin-3 count retention rises from
0.04 (decile 1) to 0.90 (decile 10), and MAPQ ≥ 2 from 0.10 to 1.00; HG002 clean margin-3 rises
from 0.31 to 0.67 (some non-monotonicity in the top deciles), while edits ≤ 10 is flat
(0.76–0.85 CHM13; 0.75–0.85 HG002). Thus filters change not only the number of contacts but which
weight quantiles contribute; the arm-pair-stratified null shows this weight selectivity has little
additional effect on the Mantel once the arm-pair retention profile is fixed.

---

## 6. MAPQ vs edit margin: different information and calibration

`tables/mapq_margin_overlap.tsv`, `tables/conditional_retention_mapq_margin.tsv`,
`tables/mapq_margin_correlations.tsv`.

- **Overlap depends on the genome and on which MAPQ field is used.** On clean-arm exact contacts,
  MAPQ ≥ 2 and margin ≥ 3 overlap strongly in CHM13 (283 and 225 retained from 489; both 220;
  Jaccard 0.764; P(margin≥3 | MAPQ≥2)=0.777; P(MAPQ≥2 | margin≥3)=0.978) but in HG002 MAPQ ≥ 2 is
  a tiny subset of margin ≥ 3 (26 and 877 from 1,435; both 19; Jaccard 0.021; P(margin≥3 |
  MAPQ≥2)=0.731; P(MAPQ≥2 | margin≥3)=0.022). After resting on readable/edits≤10/no-overlap/
  no-copy base (423 CHM13, 1,143 HG002): CHM13 Jaccard 0.873 (both 220/247 & 225); HG002 Jaccard
  0.022 (both 19/20 & 877; P(margin≥3 | MAPQ≥2)=0.950, P(MAPQ≥2 | margin≥3)=0.0217).
- **Conditional retention** (readable/edits ≤ 10/no-overlap/no-copy base, 423 CHM13 / 1,143
  HG002 contacts): CHM13 clean fraction margin ≥ 3 by MAPQ bin is 0.070 (MAPQ 0), 0.015 (MAPQ 1),
  0.606 (MAPQ 2), 0.935 (MAPQ ≥ 3); HG002 clean is 0.751 (MAPQ 0), 0.775 (MAPQ 1), 0.750 (MAPQ 2,
  n=4), 1.000 (MAPQ ≥ 3, n=16) — HG002 margin is already high almost everywhere (749/1,435 have
  margin 9), so margin does not select by MAPQ there. Conversely, fraction MAPQ ≥ 2 by margin bin:
  CHM13 0.044 (margin 0), 0.297 (1), 0.875 (2), 0.952 (3–8), 0.979 (9); HG002 0 (margin 0 and 1),
  0 (2), 0.016 (3–8), 0.023 (9). Spearman correlations with margin: allValidPairs `min(m_mq)` vs
  margin 0.704 CHM13 / 0.090 HG002 on clean exact contacts; places re-aligned `min(pl_mq)` vs
  margin 0.909 / 0.703. So the two MAPQ fields behave similarly to each other but differently across
  genomes; **edit margin captures mapping ambiguity that allValidPairs MAPQ misses in HG002**,
  while CHM13's wide-range MAPQ largely tracks margin. Own edits are weakly or negatively
  correlated with margin (CHM13 −0.35, HG002 −0.47 on clean exact contacts).
- **Calibrated placement probabilities** from the planted-contact Hi-C simulation
  (`tables/margin_calibration_curve.tsv`, `tables/calibration_human_hic.tsv`; verified against
  `step4b_margin_other.tsv`; truth from read-name coordinates + `{g}_null.domains.tsv`):
  among contacts with other-chromosome columns and own edits ≤ 10, exact margin 0 is only 32.1%
  true (HG002) / 33.3% (CHM13), margin 1 is 98.1% / 98.7% true, and margin ≥ 2 is 100% (HG002) /
  99.90–100% (CHM13). Cumulative thresholds: margin 1 accuracy 98.9% / 99.3% with true-contact
  retention 55.4% / 63.9%; margin 2 accuracy 100% with retention 24.9% / 28.9%; margin 3 accuracy
  100% with retention 14.3% / 16.4%. MAPQ ≥ 2 accuracy is 91.8% HG002 / 98.4% CHM13 but retains
  only 5.1% / 42.1% of true contacts; MAPQ ≥ 1 is only 44.1% / 50.7% accurate (though retains
  69.6% / 93.0%). **On these simulated PHR contacts, margin thresholds dominate MAPQ ≥ 2 on the
  accuracy–retention tradeoff.** (These are PHR-planted contacts, not flank contacts; transfer is
  Lane C's remit, not verified here.)
- **Weighted contacts on the real clean-arm flank data** (`tables/weighted_contacts_flank.tsv`,
  `tables/accuracy_retention_tradeoff_real.tsv`): applying the Hi-C calibrated P(true | margin)
  weights (margin 0 → 0.321/0.333, margin 1 → 0.981/0.987, margin ≥ 2 → 1; missing-other → 0.202/
  0.304 as sensitivity) to the 423 CHM13 / 1,056 defined HG002 base contacts gives Mantel rho
  0.1073 / 0.1360, essentially the same as unweighted base (0.1004 / 0.1303) and hard margin ≥ 3
  (0.1101 / 0.1433). Weighting by the MAPQ-bin calibrations lowers HG002 to 0.1142 (most contacts
  have MAPQ 0/1 with only 27–44% calibrated accuracy) and leaves CHM13 at 0.1047. Across margin
  thresholds 0–9 the real clean-arm Mantel stays within 0.096–0.113 (CHM13) and 0.115–0.143
  (HG002); MAPQ thresholds 0–20 give 0.098–0.119 (CHM13) and 0.021–0.136 (HG002, collapsing at
  MAPQ ≥ 2 because only 20 contacts remain). No weighting or threshold materially strengthens the
  residual; the highest CHM13 value (0.119 at MAPQ ≥ 10, n=202) has the same wide bootstrap
  uncertainty as the other clean-arm rows.
- **Technology dependence** (`tables/accuracy_retention_margin_tech.tsv`; Hi-C recomputed from
  `wgh`; Pore-C/CiFi rows copied from committed `data/audit_sources/flank_bridge/
  step4b_margin_other.tsv`, not independently re-derived here): at margin 1 accuracy is 99.3%
  (Hi-C CHM13), 98.9% (Hi-C HG002), 99.3% (Pore-C), 100.0% (CiFi), but loss of true contacts is
  36.1%, 44.6%, 45.8%, 29.2% respectively; at margin 3 all reach 100% accuracy but lose 83.6%,
  85.7%, 86.5%, 68.5% of true contacts; at margin 9 they lose 97.4%, 98.6%, 98.0%, 92.8%. A single
  fixed edit gap is therefore not transferable across technologies without a per-technology
  accuracy–retention calibration; in particular CiFi retains substantially more true contacts at
  the same margin than Pore-C.

---

## 7. Files and reproducibility

Scripts (`reconciliation/lanes/B/scripts/`):
`laneB_lib.py`, `01_reproduce_series.py`, `02_thinning.py`, `03_retention.py`,
`03b_stratified_thinning.py`, `04_clean_arms.py`, `05_mapq_margin_calibration.py`,
`06_similarity_summary.py`, `07_misc_summary.py`; each run log is the adjacent `.log` file.

Machine-readable tables (`reconciliation/lanes/B/tables/`):
`thinning_vs_filter.tsv` (deliverable), `retention_by_similarity.tsv` (deliverable),
`thinning_stratified.tsv`, `actual_steps_summary.tsv`, `retention_continuous.tsv`,
`retention_similarity_summary.tsv`, `retention_by_arm.tsv`, `retention_by_mappability.tsv`,
`retention_by_sequence_class.tsv`, `retention_by_weight.tsv`, `side_class_stats.tsv`,
`sim_thresholds.tsv`, `clean_arm_exclusion.tsv`, `clean_arm_leave_one_out.tsv`,
`clean_arm_composition.tsv`, `mapq_margin_overlap.tsv`, `conditional_retention_mapq_margin.tsv`,
`mapq_margin_correlations.tsv`, `margin_calibration_curve.tsv`, `calibration_human_hic.tsv`,
`accuracy_retention_margin_tech.tsv`, `weighted_contacts_flank.tsv`,
`accuracy_retention_tradeoff_real.tsv`, `exact_top_arm_pairs.tsv`, `key_stages.tsv`,
`decomposition_of_drop.tsv`. Command history, md5 checks of inputs/scripts: `commands.log`.

Caveats: (i) all thinning draws and bootstrap resamples are over the 50 kb arm-level contact
matrices; 20/10 kb resolutions are Lane A's remit; (ii) the 50 kb bins used in the published
statistic overlap the PHR by up to 50 kb and include far overhang — the exact-window pair counts
reproduce `series2` exactly; (iii) Pore-C/CiFi calibration rows were taken from the committed
`step4b_margin_other.tsv` and need Lane C's independent truth verification.

---

**What is established**

1. The flank-bridge 50 kb series is exactly reproducible from the raw pairs/reads/places/bins
   (`01_reproduce_series.py` ALL OK): published all-arm 0.5330 (CHM13) / 0.5243 (HG002); exact
   100 kb window all arms 0.2016 / 0.3415; clean arms 0.1005 / 0.1599.
2. The drop from the published values to the exact-window clean-arm values is **not** explained by
   random information loss. Exact-window selection: actual 0.202/0.342 vs random thinning of the
   published universe at the same retained count 0.443 ± 0.022/0.482 ± 0.017 (z = −11.1/−8.4).
   Clean-arm exclusion: actual 0.101/0.160 vs random same-size arm subsets 0.200 ± 0.030/0.339 ±
   0.045 (z = −3.3/−4.0; 0.02%/0% lower tail).
3. The structural origin is sequence-class and arm composition: PHR-side bin overhang contacts
   alone give Mantel 0.565 (CHM13) and 0.520 (HG002) and carry 73.8%/42.2% of the normalized val;
   excluded PHR-flank arms carry 79.5%/85.7% of exact-window contacts, and within pairs involving
   them 95.1%/99.0% of normalized val is in the top similarity class (vs 48.2%/41.2% among
   clean-clean pairs); a few excluded-arm pairs (chr15_p–chr22_p, chr13_p–chr22_p, chrX_p–chrY_p,
   etc.) dominate the all-arm exact matrix.
4. Once restricted to clean arms, all read-level filters (MAPQ ≥ 2, edits ≤ 10, no overlap, no
   copies, margins 0/1/2/3/9, cumulatively or alone) are consistent with random thinning of the
   clean-arm universe at the same retained contact count: actual rho never falls outside the
   thinning distribution in a way that survives arm-pair stratification (the largest lower-tail
   deviation is HG002 edits ≤ 10, z = −1.55; margins in CHM13 are above thinning mean, z = +0.3 to
   +1.2). Actual vs stratified null differs by ≤ ~0.003.
5. Filters are not similarity-neutral: margin and MAPQ preferentially discard contacts in the
   top similarity quarter (top/low weight-retention ratio 0.55/0.84 for margin 3 on clean arms;
   0.26/0.05 on all arms), while edits/overlap/copies are near-neutral. On clean arms the margins
   also increase arm-pair coverage relative to random thinning (empty pairs 337 vs 375 CHM13;
   169 vs 183 HG002), and the residual full-matrix rho on CHM13 clean arms after margin 3 is
   driven by the non-empty pattern (non-zero-only rho −0.013), whereas HG002 retains a small
   non-zero association (rho 0.119).
6. MAPQ and edit margin capture different information across genomes: on clean arms their retained
   sets overlap strongly in CHM13 (Jaccard 0.873 on the readable/edits≤10 base) but barely in
   HG002 (Jaccard 0.022; MAPQ ≥ 2 retains 20/1,143 while margin ≥ 3 retains 877/1,143). In Hi-C
   planted-contact calibration, margin 1 gives 98.9–99.3% accuracy at 55–64% true-contact
   retention, margin 3 gives 100% accuracy at only 14–16% true retention, and MAPQ ≥ 2 gives
   91.8–98.4% accuracy at only 5–42% true retention; calibrated weighted contacts on clean flank
   data stay at rho 0.107/0.136 (margin weights) to 0.105/0.114 (MAPQ weights), i.e. no new
   strength appears. The same margin has very different true-contact retention across Hi-C,
   Pore-C and CiFi, so a single edit gap is not transferable across technologies.

**What is uncertain**

1. Whether the weak clean-arm residual (0.10–0.16; bootstrap CIs all include 0; ~225–877
   contacts) is genuine biological proximity or residual mapping/composition artifact. Lane B
   shows it is not *mere random thinning* of the clean contacts, but cannot separate genuine
   signal from a structured artifact.
2. The transfer of the PHR-planted calibration (margin P(true), MAPQ P(true), weighted contacts)
   to flank contacts is unverified; the calibration subset conditions on other-chromosome columns
   available (15,832/34,389 HG002 rows; 13,246/23,289 CHM13), and the missing-other group has its
   own unknown composition. Pore-C/CiFi rows were not independently recomputed here.
3. The arm-level bootstrap uncertainty is much larger than the thinning uncertainty (bootstrap SD
   ≈ 0.07–0.09, 95% interval ≈ 0.3 wide, vs thinning SD ≈ 0.02–0.03 at these n). The clean-arm
   subsets are small (489/1,435 weighted pairs; 486/517 arm pairs), so distinctions among margin
   levels 1–9 are weakly resolved.
4. Resolution dependence (10/20 kb), alternative similarity/contact statistics (continuous vs
   categorical, Poisson models with exposure offsets) and possible haplotype-level structure are
   outside Lane B; Lane A/D cover them.
5. The exact reason why the excluded PHR-flank arms have such extreme contact concentration (e.g.
   whether it is real proximity, copy-number/balance-weight structure, or mappability) is not
   resolved by thinning alone. The existing contact-free flank maps (FINDINGS §4, not independently
   re-analysed here) give clean-arm rho 0.071–0.087 CHM13 and −0.004–0.083 HG002 against real
   0.100/0.160, and real clean contacts thinned to those simulation counts (125–210 pairs) put the
   simulations inside the thinned real distribution (44–64%, 0.6–41% of draws at or below); thus
   at the small clean-arm counts the residual is also compatible with contact-free simulation and
   needs Lane C's filter-ladder calibration before being called genuine.

**What would distinguish**

1. **Calibrated contact-free simulations on the exact clean-flank window** with the same reads,
   errors, alternative placements, repeat composition and margins/MAPQ, analysed with this exact
   thinning protocol: if they reproduce the observed clean-flank rho and its filter response
   (including the top/low retention gradient and coverage changes), no genuine residual is needed;
   if they fall below the observed matrix across similarity classes, a genuine component remains.
2. **Technology-independent placement**: run the same clean-flank analysis on Pore-C/CiFi (longer
   reads, different edit-gap calibration) and on haplotype-phased placements; a residual that
   survives across technologies with known true placements argues against a pure Hi-C mapping
   artifact, while a technology-specific collapse argues for artifact.
3. **Matched non-subtelomeric duplication controls** with the same bin-overhang and clean-arm
   pipeline: if the same "published-bin → exact-window → clean-arm" drop and the same residual
   appear for matched duplications, the effect is generic to repeat-rich flanks rather than PHR
   proximity.
4. **Direct read-level audit of the few dominating arm pairs** (e.g. chr15_p–chr22_p in CHM13,
   chrX_p–chrY_p and chr13_p–chr22_p in HG002, chr10_q–chr4_q in clean arms) including read
   origins, edit margins, sequence composition and balance weights; this would determine whether
   the arm-pair retention profile that drives the effect is biological or technical.
5. **Independent replication on additional genomes** (six-genome series already suggests
   mean clean-arm rho 0.176 at margin 3) using the same thinning decomposition: if the clean-arm
   residual is consistent across genomes and not reproduced by contact-free simulations, it would
   become evidence for a weak genuine association; if it tracks the number of available contacts
   and arm composition, it would be explained by structured loss alone.
