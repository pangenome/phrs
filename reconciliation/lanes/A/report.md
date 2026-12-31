# Lane A — Reconcile the human flank analysis

**Worker:** Lane A (worker) · 2026-12-31 · branch `contact-reconciliation` (read-only use of the repo; no git operations; all outputs written under `reconciliation/lanes/A/` only).
**Data:** `/home/erikg/phrs`, `/moosefs/guarracino/HPRCv2/PHR_III/`.
**Reproduce with:** `scripts/00_weights_from_mcool.py` → `01_original_flank.py` → `02_bridge.py` (through `scripts/run_bridge_all.sh`) → `03_side_shares.py` → `04_clean_arms.py` → `05_influence.py` → `06_six_genomes.py` → `07_sim_check.py` → `08_build_tables.py` → `09_verify_bridge.py` → `10_rebuild_check.py`; exact commands in `commands.log`.

## 0. Short summary

- The published flank Mantel values are **reproduced exactly** from the stored `pggb_final33/cascade_flank` matrices: inter-chromosomal arm-pair Spearman Mantel on 688 (CHM13, 38 arms) / 803 (HG002, 41 arms) pairs, similarity `1 − arm Jaccard distance`, zero-contact pairs included as zero. 50 kb: **0.5329678 (CHM13), 0.5242578 (HG002)**; 20 kb: 0.4433647 / 0.4470377; 10 kb: 0.3186887 / 0.3828836; permutation p = 9.999e-5 in all six.
- The published 50 kb flank matrices are **dominated by whole-bin overhang into the PHR**: with three 50 kb bins covering the 100 kb window, **73.79 % (CHM13) / 37.66 % (HG002)** of the balanced weight has at least one mate on the PHR side of the exact 100 kb window (`side_shares.tsv` reproduced exactly; position-level definition). Pairs with a PHR-side mate alone give rho **0.5649 (CHM13) / 0.5200 (HG002)**; the exact-window subset gives 0.2016 / 0.3415.
- **Even on the “clean” arms** (arms whose 100 kb flank is 100 % PHR in the 5 Mb call), the published bins still put **87.41 % (CHM13) / 72.78 % (HG002)** of their weight on pairs with a PHR-side mate; only 489 / 1435 finite-weight pairs (7.0 % / 17.8 %) are wholly inside the exact 100 kb window.
- Exact 100 kb window (both mates inside): all arms **0.202 (CHM13, 2416 pairs) / 0.342 (HG002, 10064)**; clean arms **0.101 (CHM13, 516 pairs / 489 wt) / 0.160 (HG002, 1442 / 1435)**; clean arms without acrocentric p and sex chromosomes (31 / 32 arms): **0.080 / 0.138**.
- The whole filter ladder was recomputed independently from the source pairs, read tables and places tables: across 24 genome × resolution × arm-set combinations (672 rows) **all pair counts match the stored `series2` tables exactly**; rho, permutation p and bootstrap bounds match to the stored 6-digit formatting (max |Δrho| 4.97e-7, max |Δp| 4.58e-7, max |Δboot| 5.0e-7). Clean arms, 50 kb: margin 3 **0.1101 [−0.053, 0.253] (247 pairs / 225 wt; 337 empty arm pairs)** in CHM13 and **0.1433 [−0.029, 0.305] (882 / 877; 169 empty)** in HG002; margin 9 0.1128 / 0.1148; MAPQ ≥ 2 alone 0.0994 (309) / 0.0308 (26); MAPQ ≥ 2 + margin 3 0.1084 (242) / 0.0467 (19).
- MAPQ ≥ 2 removes most contacts (82.5 % CHM13, 97.0 % HG002 of the exact-window all-arm pairs); own-edit ≤ 10 removes ~18 % with a modest rho change; the mate-overlap filter removes 47 % of HG002 pairs (52 % after edits) with essentially **no** rho change; the copy filter removes nothing in either genome; margin thresholds remove contacts progressively without a large rho change on clean arms.
- Six-genome extension (places tables, clean arms, margin 3): mean per-genome rho **0.1762** (CHM13 0.1102, HG002 0.1455, HG00658 0.1967, NA19036 0.1500, HG02148 0.1917, HG02559 0.2631), rho of summed contacts **0.1945** at 0–100 kb; at 100–600 kb mean **0.1989** (summed 0.1957). All 128 `m6b.tsv` rows reproduce to <5e-5 and all `item3_combined.tsv` contact counts match exactly.
- Contact-free simulations on the overlapping bins reproduce the published correlation: CHM13 0.5168–0.5438, HG002 0.5003–0.5135 against real 0.5330 / 0.5243 (from stored step-2 matrices).
- **Discrepancies found** (details in §3.5): a wrong parenthetical 20/10 kb clean-arm value in `FINAL_TABLE.md` §B; a systematic ~0.002 difference for HG002 clean margin 3 between the HiC-Pro-position series (0.1433) and the re-aligned-places `m6b`/`step3` value (0.1455), which are mixed in `FINAL_TABLE.md`; a 1/17 pair count difference in the `FINDINGS.md` PHR-side counts; misleading `phr_start/phr_end` column names in `windows.tsv` (1 Mb read-search window, not the 100 kb flank); and a hard-coded `/tmp/fb` path in `fb_series.py` for the clean-arm table. No discrepancy changes any rounded published number except the parenthetical 20/10 kb values.

---

## 1. Original flank statistic reconstructed exactly

### 1.1 Where the data are and provenance checks

| object | path | check |
|---|---|---|
| original flank matrices | `/moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/cascade_flank/flank_{CHM13,HG002}_hic_{50000,20000,10000}/` | md5s recorded in `tables/original_md5.txt`; 50 kb matrices identical to `simhic_final33/upstream/flank_*` and to `pggb_clean28` 50 kb |
| arm distance matrix | `data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv` | 41 arms, 41 × 41, md5 `fefb2136…` |
| 213-seed (“run”) partition | `data/hprcv2.1Mb.subtelo.arm-leiden.communities.tsv` | 41 arms, 15 communities; md5 `9080201a…` |
| 754-seed partition | `data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv` | 41 arms, 15 communities; md5 `0b95742b…` |
| flank-bridge audit copies | `data/audit_sources/flank_bridge/` | `series2_*`, `thin2_*`, `step2_mantel_inter`, `step4b_margin_other`, `armsets_phrflank` md5-identical to `/moosefs/.../flank_bridge/tables/` |
| HiC-Pro pairs in flank bins | `/moosefs/.../simhic_final33/flank_bridge/step3/pairs_flank_{G}.v3.tsv.gz` | md5 `24aeed91…` (CHM13, 27,344 pairs) / `af3f7757…` (HG002, 51,318 pairs), matching the `.md5` manifests |
| read-level tables | `/moosefs/.../simhic_final33/realdist/neighbours/{G}.{reads,places}.tsv.gz` | `places` copies in `flank_bridge/data_fb/` md5-identical (`477d144f…`, `c0cbb045…`) |
| 5 Mb PHR call | `/moosefs/.../flank5mb/sat5mb/full5mb48/F001full.f773342.all18794.calls.tsv` | md5 `0edea9c8…` = MANIFEST origin_md5 |

Note: `pggb_clean28/cascade_flank` is an older snapshot (Nov 28): its 50 kb **contact** matrices are byte-identical to `pggb_final33`, but its 20/10 kb matrices differ, and its `global_test.tsv` used a different (clean28) distance matrix. Only `pggb_final33` reproduces the published 20/10 kb checkpoints. Do not use `pggb_clean28` for those.

### 1.2 Definitions, universe, normalisation, zeros

- **Arm-pair universe (Mantel):** unordered pairs of distinct arms on different chromosomes, among arms present in the arm distance matrix. CHM13: 38 arms, **688** pairs; HG002: 41 arms, **803** pairs. The same matrices over all arm pairs (including same-chromosome p/q pairs) give 703 / 820 pairs and rho 0.5251942 / 0.5224516 (the values in `global_test.tsv`).
- **Similarity:** `1 − D` where `D` is the final33 arm Jaccard-distance matrix (`data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv`; range 0.0097–1.0, so similarity 0–0.990).
- **Contact matrix:** stored per-haplotype-label matrices (CHM13 38 labels = 38 arms; HG002 77 labels = 36 arms with 2 labels + 5 single-copy arms = 41 arms; the 5 single-copy arms are chr20_q, chrX_p, chrX_q, chrY_p, chrY_q). Cells are ICE-balanced contact sums over the bins returned by cooler fetch for the 100 kb flank window of each end, divided by the sum of the two region lengths and normalised by the global off-diagonal maximum. Collapsing to arms is the mean over the ordered haplotype-label combinations (4 combinations for a two-copy × two-copy arm pair; 2 for two-copy × single-copy). The global maximum cancels in Spearman rho.
- **Published-bin overhang:** at 50 kb the 100 kb flank window overlaps **three** 50 kb bins (150 kb): one bin lies wholly inside the window, one overhangs 25 kb on the PHR side, one overhangs 25 kb on the far side (edge coordinates are not multiples of 50 kb). Hence the published matrix sums contacts from outside the 100 kb window, including up to ~25 kb of PHR sequence per mate.
- **Zeros:** zero-contact arm pairs are retained in the Mantel pair universe (tied lowest rank). At 50 kb: CHM13 **274 / 688** zero arm pairs (39.8 %), with arms chr13_p and chr14_p having no inter-chromosomal contact at all; HG002 **167 / 803** (20.8 %), arm chr21_p with no contact. Zero pairs have lower mean similarity (CHM13 0.0315 vs 0.0994; HG002 0.0182 vs 0.0828). Dropping zero-contact arms (`inter_contact` in `scripts/hic/bw_mantel_pairsets.tsv`) gives 0.5520370 (CHM13, 36 arms/616 pairs) and 0.5370195 (HG002, 40/764); independently reproduced.
- **B/W:** computed at the haplotype-label level on the stored matrix; “all” includes same-chromosome haplotype pairs (notably the two haplotypes of one arm, whose contact can approach 1.0), “inter” drops same-chromosome label pairs. The paper’s quoted **0.0013** is HG002 Hi-C 20 kb flank B/W **run partition, all pairs** = 0.00130037 (inter = 0.015378); the quoted **0.028** is the HG002 Hi-C 20 kb **PHR** matrix `run/all` row of `scripts/hic/bw_mantel_pairsets.tsv` (0.02815196; inter = 0.055811). Both are therefore “all-pair” B/W values, not inter-chromosomal values.

### 1.3 Reproduction from the stored matrices (`tables/original_stats.tsv`)

| genome | res | hap labels | arms | inter pairs | rho_inter | p_perm (10k) | rho_all | empty pairs | arms no contact | BW_run all / inter | BW_754 all / inter |
|---|---|---|---|---|---|---|---|---|---|---|---|
| CHM13 | 50000 | 38 | 38 | 688 | **0.53296779** | 9.999e-5 | 0.52519416 | 274 | 2 | 0.056652 / 0.057990 | 0.052947 / 0.054186 |
| CHM13 | 20000 | 38 | 38 | 688 | **0.44336470** | 9.999e-5 | 0.43866821 | 353 | 2 | 0.055592 / 0.056905 | 0.052827 / 0.054063 |
| CHM13 | 10000 | 38 | 38 | 688 | **0.31868866** | 9.999e-5 | 0.31683938 | 399 | 2 | 0.070561 / 0.072228 | 0.065849 / 0.067390 |
| HG002 | 50000 | 77 | 41 | 803 | **0.52425777** | 9.999e-5 | 0.52245158 | 167 | 1 | 0.002144 / 0.018320 | 0.002037 / 0.017318 |
| HG002 | 20000 | 77 | 41 | 803 | **0.44703773** | 9.999e-5 | 0.44585043 | 243 | 1 | **0.001300** / 0.015378 | 0.001211 / 0.014177 |
| HG002 | 10000 | 77 | 41 | 803 | **0.38288355** | 9.999e-5 | 0.38066619 | 275 | 1 | 0.001080 / 0.015173 | 0.000999 / 0.013883 |

All six rho values, the `all`-pair rho, `global_test.tsv` within/between means and all stored `bw_mantel_pairsets.tsv` B/W values match to the printed precision (max difference <1e-8). `global_test.tsv` reports permutation p = 0.0; our 10,000-permutation p is 9.999e-5.

**Bridge matrix proportionality check** (`tables/rebuild_and_zeros_check.tsv`): rebuilding the 50 kb published-bin matrix from `pairs_flank_<G>.v3.tsv.gz` and the 50 kb balance weights (extracted from the real mcool; 0 mismatches out of 61,110 / 120,013 bins against `data_fb/{G}_50000_bins.tsv.gz`) gives an arm matrix exactly proportional to the stored one for all nonzero shared arm pairs: ratio 7.56924e-7 (CHM13, 414 pairs, relative spread 1.23e-5) and 5.61798e-6 (HG002, 636 pairs, spread 1.51e-5), the spread being the 6-significant-digit weight rounding.

---

## 2. Sequential bridge recomputed independently

### 2.1 Implementation and agreement with the stored bridge tables

`scripts/02_bridge.py` starts from the same inputs as `fb_series.py` (HiC-Pro pairs `step3/pairs_flank_<G>.v3.tsv.gz`, 10/20/50 kb balance weights from the mcool, read tables, places table, the verbatim `contact_copies.py` copy detector, the final33 distance matrix and `armsets_phrflank.tsv`) but is independent code. It builds the arm matrix with fixed weights, window-length normalisation (`sz(end1)+sz(end2)`) and mean over the ordered haplotype-end combinations, then computes the inter-chromosomal Spearman Mantel rho, shared arm-label permutation p (10,000), arm-resampling bootstrap [2.5, 97.5] (2,000 draws, same seed as the stored series), empty arm pairs and B/W with the 754-seed partition.

For all 24 genome × resolution × armset (0–3) combinations, 28 steps each = **672 rows** (`tables/bridge_vs_stored.tsv`):
- pair counts (`pairs_step`, `pairs_weight`, `n_arms`, `n_pairs`, `n_empty_pairs`, `n_arms_no_contact`): **0 mismatches**;
- rho max |Δ| **4.97e-7**, p_perm max |Δ| **4.58e-7**, bootstrap max |Δ| **5.0e-7** (stored tables print 6 significant digits);
- B/W_754 agrees except two HG002 10 kb armset-3 rows where |Δ| = 3.6e-5 on values ~10^3 (relative <1e-7);
- 54 bootstrap entries per bound (of 672 × 2) are finite in our recompute where the stored table has `nan`: these are sparse rows (16–28 pairs) where some arm resamples are degenerate and `fb_series.py` propagates NaN through `np.percentile`; our script filters non-finite draws. No reported (≥100-pair) interval is affected.

### 2.2 50 kb stepwise bridge (our recomputation; weighted pairs = pairs with both bins finite weight)

#### All arms (38 CHM13, 41 HG002; 688 / 803 arm pairs)

| step | CHM13 pairs (wt) | CHM13 rho [95 % CI] | CHM13 p | empty | HG002 pairs (wt) | HG002 rho [95 % CI] | HG002 p | empty |
|---|---|---|---|---|---|---|---|---|
| pub_bins_all | 12562 (12369) | 0.533 [0.346, 0.656] | 9.999e-5 | 274 | 29289 (28656) | 0.524 [0.330, 0.650] | 9.999e-5 | 167 |
| ex_all | 2416 (2385) | 0.202 [0.052, 0.331] | 0.0002 | 474 | 10064 (10050) | 0.342 [0.153, 0.510] | 9.999e-5 | 326 |
| ex_readable | 2415 (2384) | 0.202 [0.053, 0.330] | 0.0002 | 474 | 10048 (10034) | 0.341 [0.146, 0.506] | 9.999e-5 | 326 |
| ex_f_mapq2_alone | 423 (397) | 0.212 [0.048, 0.349] | 0.0002 | 496 | 297 (297) | 0.073 [−0.069, 0.209] | 0.0431 | 762 |
| ex_f_edits10_alone | 1975 (1946) | 0.197 [0.046, 0.333] | 0.0003 | 494 | 8325 (8313) | 0.329 [0.132, 0.488] | 9.999e-5 | 360 |
| ex_f_nooverlap_alone | 2260 (2230) | 0.202 [0.039, 0.342] | 0.0002 | 474 | 5289 (5275) | 0.344 [0.153, 0.506] | 9.999e-5 | 327 |
| ex_f_nocopies_alone | 2415 (2384) | 0.202 [0.052, 0.335] | 0.0002 | 474 | 10048 (10034) | 0.341 [0.144, 0.506] | 9.999e-5 | 326 |
| ex_f_margin0_alone | 1851 (1823) | 0.196 [0.048, 0.337] | 0.0003 | 494 | 3877 (3866) | 0.326 [0.141, 0.485] | 9.999e-5 | 362 |
| ex_margin1 | 336 (313) | 0.202 [0.053, 0.337] | 0.0004 | 514 | 987 (981) | 0.392 [0.189, 0.554] | 9.999e-5 | 415 |
| ex_margin2 | 261 (239) | 0.189 [0.040, 0.339] | 0.0007 | 527 | 921 (916) | 0.395 [0.210, 0.548] | 9.999e-5 | 437 |
| ex_margin3 | 253 (231) | 0.207 [0.061, 0.340] | 0.0004 | 533 | 887 (882) | 0.393 [0.216, 0.541] | 9.999e-5 | 450 |
| ex_margin9 | 210 (189) | 0.207 [0.057, 0.343] | 0.0004 | 555 | 754 (750) | 0.356 [0.164, 0.505] | 9.999e-5 | 488 |
| ex_mapq2_edits10 | 352 (328) | 0.205 [0.048, 0.344] | 0.0003 | 515 | 184 (184) | 0.112 [−0.026, 0.252] | 0.0036 | 772 |
| ex_mapq2_margin3 | 247 (225) | 0.206 [0.052, 0.339] | 0.0004 | 537 | 21 (21) | 0.096 [−0.019, 0.198] | 0.0102 | 783 |
| ex_mapq2_margin9 | 206 (185) | 0.200 [0.061, 0.344] | 0.0005 | 557 | 17 (17) | 0.090 [−0.024, 0.183] | 0.0148 | 787 |

(`ex_nooverlap` and `ex_nocopies` cumulative rows are shown in the clean-arm table below; for all arms ex_nooverlap = 1851/1823, rho 0.196, and ex_nocopies is identical.)

#### Clean arms (32 CHM13, 33 HG002; 486 / 517 arm pairs; arms whose 100 kb flank is 100 % PHR in the 5 Mb call removed)

| step | CHM13 pairs (wt) | CHM13 rho [95 % CI] | CHM13 p | empty | HG002 pairs (wt) | HG002 rho [95 % CI] | HG002 p | empty |
|---|---|---|---|---|---|---|---|---|
| pub_bins_all | 7158 (7009) | 0.484 [0.287, 0.617] | 9.999e-5 | 123 | 8682 (8078) | 0.412 [0.263, 0.543] | 9.999e-5 | 28 |
| ex_all | 516 (489) | **0.101 [−0.051, 0.247]** | 0.0536 | 299 | 1442 (1435) | **0.160 [−0.029, 0.335]** | 0.0153 | 122 |
| ex_readable | 516 (489) | 0.101 [−0.062, 0.236] | 0.0536 | 299 | 1437 (1430) | 0.160 [−0.027, 0.332] | 0.0155 | 122 |
| ex_f_mapq2_alone | 309 (283) | 0.099 [−0.052, 0.249] | 0.0649 | 310 | 26 (26) | 0.031 [−0.099, 0.156] | 0.270 | 493 |
| ex_f_edits10_alone | 456 (431) | 0.101 [−0.051, 0.253] | 0.0499 | 316 | 1166 (1159) | 0.132 [−0.048, 0.295] | 0.0310 | 145 |
| ex_f_nooverlap_alone | 507 (481) | 0.101 [−0.061, 0.245] | 0.0539 | 299 | 1418 (1411) | 0.161 [−0.027, 0.322] | 0.0149 | 123 |
| ex_f_nocopies_alone | 516 (489) | 0.101 [−0.054, 0.248] | 0.0536 | 299 | 1437 (1430) | 0.160 [−0.025, 0.328] | 0.0155 | 122 |
| ex_f_margin0_alone | 447 (423) | 0.100 [−0.055, 0.243] | 0.0507 | 316 | 1062 (1056) | 0.130 [−0.059, 0.296] | 0.0354 | 146 |
| ex_edits10 | 456 (431) | 0.101 [−0.051, 0.253] | 0.0499 | 316 | 1166 (1159) | 0.132 [−0.048, 0.295] | 0.0310 | 145 |
| ex_nooverlap (= ex_nocopies) | 447 (423) | 0.100 [−0.041, 0.248] | 0.0507 | 316 | 1150 (1143) | 0.136 [−0.039, 0.297] | 0.0287 | 146 |
| ex_margin0 | 447 (423) | 0.100 [−0.049, 0.244] | 0.0507 | 316 | 1062 (1056) | 0.130 [−0.052, 0.300] | 0.0354 | 146 |
| ex_margin1 | 263 (240) | 0.103 [−0.055, 0.256] | 0.0501 | 329 | 945 (940) | 0.136 [−0.031, 0.318] | 0.0363 | 157 |
| ex_margin2 | 251 (229) | 0.099 [−0.063, 0.252] | 0.0609 | 335 | 908 (903) | 0.142 [−0.033, 0.302] | 0.0348 | 164 |
| ex_margin3 | 247 (225) | **0.110 [−0.053, 0.253]** | 0.0457 | 337 | 882 (877) | **0.143 [−0.029, 0.305]** | 0.0356 | 169 |
| ex_margin9 | 206 (185) | 0.113 [−0.062, 0.274] | 0.0465 | 357 | 753 (749) | 0.115 [−0.066, 0.292] | 0.0845 | 203 |
| ex_mapq2_edits10 | 272 (248) | 0.100 [−0.052, 0.243] | 0.0576 | 327 | 20 (20) | 0.040 [−0.105, 0.175] | 0.213 | 498 |
| ex_mapq2_margin3 | 242 (220) | 0.108 [−0.058, 0.263] | 0.0483 | 340 | 19 (19) | 0.046 [−0.094, 0.172] | 0.187 | 499 |
| ex_mapq2_margin9 | 202 (181) | 0.105 [−0.056, 0.266] | 0.0590 | 359 | 17 (17) | 0.044 [−0.103, 0.163] | 0.191 | 501 |

#### Clean arms without acrocentric p and without sex chromosomes (31 CHM13, 32 HG002; 455 / 485 arm pairs)

This is `armset=4` (clean, also removing chrX_q/chrY_q) and is **identical in arm membership to `armset=2`** (all arms without acrocentric p and X/Y) for both genomes. Key rows:

| genome | step | pairs (wt) | rho [95 % CI] | p | empty |
|---|---|---|---|---|---|
| CHM13 | pub_bins_all | 7127 (6978) | 0.464 [0.267, 0.606] | 9.999e-5 | 105 |
| CHM13 | ex_all | 509 (482) | 0.0796 [−0.082, 0.221] | 0.0987 | 275 |
| CHM13 | ex_margin3 | 243 (221) | 0.0884 [−0.073, 0.248] | 0.0875 | 310 |
| CHM13 | ex_mapq2_margin3 | 238 (216) | 0.0872 [−0.089, 0.253] | 0.0900 | 313 |
| HG002 | pub_bins_all | 8637 (8033) | 0.401 [0.245, 0.539] | 9.999e-5 | 19 |
| HG002 | ex_all | 1426 (1419) | 0.1376 [−0.051, 0.323] | 0.0358 | 103 |
| HG002 | ex_margin3 | 867 (862) | 0.1321 [−0.038, 0.309] | 0.0514 | 149 |
| HG002 | ex_mapq2_margin3 | 18 (18) | 0.0492 [−0.089, 0.179] | 0.189 | 468 |

### 2.3 What each change does, and why contacts disappear

Exact 50 kb attrition decomposition (`tables/attrition_50kb.tsv`; pairs = read pairs, “class” = similarity class of the pair). The largest changes are:

| genome / set | transition | pairs lost | rho before → after | what happens |
|---|---|---|---|---|
| CHM13 all | pub bins → exact 100 kb | 10146 | 0.533 → 0.202 | 6700 of the dropped pairs (66 %) have a PHR-side mate; 3446 are far-side-only |
| HG002 all | pub bins → exact 100 kb | 19225 | 0.524 → 0.342 | 11400 (59 %) PHR-side mate; 7825 far-side-only |
| CHM13 clean | pub bins → exact 100 kb | 6642 | 0.484 → 0.101 | 87.4 % of clean-arm published weight is PHR-side |
| HG002 clean | pub bins → exact 100 kb | 7240 | 0.412 → 0.160 | 72.8 % of clean-arm published weight is PHR-side |
| CHM13 all | exact → readable | 1 | 0.202 → 0.202 | pair absent from read table |
| HG002 all | exact → readable | 16 | 0.342 → 0.341 | absent from read table |
| CHM13 all | readable → edits ≤ 10 | 440 | 0.202 → 0.197 | 18.2 % of exact pairs lost |
| HG002 all | readable → edits ≤ 10 | 1723 | 0.341 → 0.329 | 17.1 % lost |
| CHM13 all | edits ≤ 10 → no overlap | 124 | 0.197 → 0.196 | 6.3 % of the remaining |
| HG002 all | edits ≤ 10 → no overlap | 4359 | 0.329 → 0.330 | 52.3 % of the remaining lost; rho unchanged |
| both | no overlap → no copies | 0 | unchanged | copy filter removes 0 pairs at 50 kb (0 of 370 / 1312 candidate reads) |
| CHM13 / HG002 all | margin 0 (places) | 0 / 89 | 0.196 → 0.196 / 0.330 → 0.326 | HG002: 89 pairs lost because the re-aligned read places are not a valid inter-chromosomal pair (coordinate mismatch with HiC-Pro) |
| CHM13 / HG002 all | margin 0 → ≥ 1 | 1515 / 2890 | 0.196 → 0.202 / 0.326 → 0.392 | most lost pairs are top-similarity class (1471 / 2790) |
| CHM13 / HG002 clean | margin 2 → ≥ 3 | 4 / 26 | 0.099 → 0.110 / 0.142 → 0.143 | small |
| CHM13 / HG002 clean | margin 3 → ≥ 9 | 41 / 129 | 0.110 → 0.113 / 0.143 → 0.115 | |

Single filters (not cumulative) on clean arms: MAPQ ≥ 2 reduces 516 → 309 pairs (CHM13) and 1442 → 26 (HG002), rho 0.099 / 0.031; own edits ≤ 10 reduces to 456 / 1166, rho 0.101 / 0.132; no overlapping mates alone reduces to 507 / 1418, rho 0.101 / 0.161; copies alone removes nothing (516 / 1437 → identical, rho unchanged); margin ≥ 0 alone 447 / 1062, rho 0.100 / 0.130.

**Interpretation of the filter response:** the edit-limit, overlap and margin filters mostly thin the pair set; they do not concentrate or remove the similarity–contact association on clean arms (rho stays roughly 0.10 CHM13, 0.13–0.16 HG002; intervals wide and overlapping). MAPQ ≥ 2 is the destructive filter: it keeps 309/516 CHM13 and only 26/1442 HG002 pairs. Copy removal is a non-event at 50 kb. Whether the remaining clean-arm rho is real proximity or residual misplacement cannot be decided from these filter curves alone (Lane B/C).

### 2.4 20 kb and 10 kb

The exact-window pair universe is identical at all resolutions (2416 CHM13, 10064 HG002), but finite-weight pairs differ slightly (CHM13 2410 / 2412; HG002 10049 / 10047) and the weights themselves change; the published-bin overhang weight falls with resolution (PHR-side share all arms: CHM13 73.8 / 57.7 / 42.6 %, HG002 37.7 / 24.3 / 12.1 % at 50 / 20 / 10 kb; clean arms: CHM13 87.4 / 74.4 / 58.7 %, HG002 72.8 / 53.1 / 28.1 %).

| res | genome | set | step | pairs (wt) | rho [95 % CI] | p | empty |
|---|---|---|---|---|---|---|---|
| 20000 | CHM13 | all | ex_all | 2416 (2410) | 0.2138 [0.062, 0.347] | 0.0002 | 468 |
| 20000 | CHM13 | all | ex_margin3 | 253 (251) | 0.2196 [0.075, 0.350] | 0.0003 | 530 |
| 20000 | CHM13 | clean | ex_all | 516 (514) | 0.1090 [−0.043, 0.258] | 0.0462 | 293 |
| 20000 | CHM13 | clean | ex_margin3 | 247 (245) | 0.1221 [−0.043, 0.265] | 0.0334 | 334 |
| 20000 | HG002 | all | ex_all | 10064 (10049) | 0.3404 [0.154, 0.510] | 9.999e-5 | 325 |
| 20000 | HG002 | all | ex_margin3 | 887 (882) | 0.3985 [0.225, 0.542] | 9.999e-5 | 449 |
| 20000 | HG002 | clean | ex_all | 1442 (1434) | 0.1595 [−0.028, 0.331] | 0.0153 | 121 |
| 20000 | HG002 | clean | ex_margin3 | 882 (877) | 0.1521 [−0.020, 0.314] | 0.0274 | 168 |
| 10000 | CHM13 | all | ex_all | 2416 (2412) | 0.2124 [0.063, 0.348] | 0.0002 | 467 |
| 10000 | CHM13 | all | ex_margin3 | 253 (253) | 0.2171 [0.067, 0.350] | 0.0003 | 529 |
| 10000 | CHM13 | clean | ex_all | 516 (516) | 0.1061 [−0.049, 0.258] | 0.0464 | 292 |
| 10000 | CHM13 | clean | ex_margin3 | 247 (247) | 0.1194 [−0.047, 0.268] | 0.0348 | 333 |
| 10000 | HG002 | all | ex_all | 10064 (10047) | 0.3422 [0.159, 0.508] | 9.999e-5 | 325 |
| 10000 | HG002 | all | ex_margin3 | 887 (880) | 0.3990 [0.225, 0.544] | 9.999e-5 | 449 |
| 10000 | HG002 | clean | ex_all | 1442 (1432) | 0.1642 [−0.018, 0.330] | 0.0123 | 121 |
| 10000 | HG002 | clean | ex_margin3 | 882 (875) | 0.1531 [−0.016, 0.313] | 0.0246 | 168 |

The published-bin rho declines with resolution (CHM13 0.533 → 0.443 → 0.319; HG002 0.524 → 0.447 → 0.383) as the overhang share falls; the exact-window values are stable across resolutions (all arms 0.21–0.34, clean arms 0.10–0.11 CHM13, 0.16–0.16 HG002; margin 3 clean 0.12–0.15). The resolution dependence of the published result is therefore a bin-overhang effect, not a resolution dependence of the exact-window association.

### 2.5 Filter-implementation check

- Recomputing every step from `pairs_flank_<G>.v3.tsv.gz` reproduces `series2_*` exactly on counts and to rounding on rho/p/boot (§2.1), so the implementation matches the stored tables.
- The copy/overlap detector was verified by importing the verbatim `contact_copies.py` (md5 `3ae11d87…`); it reports 0 copies among margin ≥ 3 contacts in both genomes (CHM13 0 of 370, HG002 0 of 1,312), and the copy filter step is identical to the no-overlap step in every stored and recomputed row.
- One implementation caveat: `fb_series.py` hard-codes `/tmp/fb/armsets_phrflank.tsv` for arm sets ≥ 3. The file content used on the cluster was md5-identical to `data/audit_sources/flank_bridge/armsets_phrflank.tsv` (`42026971…`), so the results are unaffected, but the script is not self-contained.
- `fb_series.py` arm sets 2 and 4 describe different definitions but coincide exactly for CHM13 and HG002 (31 / 32 arms); do not treat them as independent sensitivities.

---

## 3. Independent verification of the December 30 bridge claims

### 3.1 Coordinate correction and side shares

Recomputed position-level classification of every pair in the flank bin sets (`scripts/03_side_shares.py`; weight = product of the two 50 kb balance weights, exactly the published-matrix weights):

| genome | res | in+in | far+in | far+far | phr+in | phr+phr | phr+far | any PHR-side | total weight | matches `side_shares.tsv`? |
|---|---|---|---|---|---|---|---|---|---|---|
| CHM13 | 50000 | 13.348 | 9.699 | 3.159 | 35.638 | 33.759 | 4.397 | **73.794** | 1.1909 | exact |
| HG002 | 50000 | 35.152 | 20.028 | 7.160 | 18.124 | 17.827 | 1.710 | **37.661** | 3.8000 | exact |

The same classification reproduces the FINDINGS §2 20 kb values (CHM13 in+in 30.62 %, out-overhang 13.17 %; HG002 60.70 %, 15.77 %) and 10 kb values (CHM13 50.03 %, 7.86 %; HG002 78.91 %, 9.18 %). On the clean arms, the PHR-side share is higher: CHM13 87.41 % (set 4 87.55 %), HG002 72.78 % (set 4 72.96 %). The `phr_side_pct` is the weighted share, not the pair-count share: at 50 kb all arms, 6700 / 12562 CHM13 pairs (53.3 %) and 11400 / 29289 HG002 (38.9 %) have a PHR-side mate.

Mantel rho of subsets of the published-bin universe (same matrix normalisation, all arms): CHM13 all 0.5330, PHR-side pairs only **0.5649** (matches the quoted 0.565), pairs without a PHR-side mate 0.1993, exact in+in pairs 0.2016; HG002 all 0.5243, PHR-side only **0.5200**, no-PHR 0.3471, exact 0.3415. On clean arms: CHM13 all 0.4838, PHR-side 0.5130, no-PHR 0.1047, exact 0.1005; HG002 all 0.4119, PHR-side 0.3791, no-PHR 0.2010, exact 0.1599. Thus even among clean arms the published-bin association is carried mainly by the PHR-side overhang, and the exact-window rho is the relevant statistic.

### 3.2 Clean-arm list from the 5 Mb PHR call

`scripts/04_clean_arms.py` matches each of the 78 listed ends of the six genomes (windows.tsv edge, which comes from the 500 kb call) to the 5 Mb call row using `HiC/<G>/contig_rename.tsv`, reconstructs the 100 kb flank from `edge` and `chrom.sizes`, and computes the overlap with the 5 Mb PHR interval. Result: **0 differences over all 224 genome × arm rows** of `data/audit_sources/flank_bridge/armsets_phrflank.tsv` (excluded flag, rounded coverage percentage, number of ends, and per-end percentages all match).

Excluded (100 % PHR 100 kb flank) arms:
- CHM13: `chr13_p chr14_p chr15_p chr21_p chr22_p chrX_p`
- HG002: the same six plus `chrY_p chrY_q`
- HG00658: `chr15_p chrX_p chrY_p chrY_q`
- NA19036: `chr13_p chr14_p chrX_p`
- HG02148: `chr14_p chr21_p chr22_p chrX_p`
- HG02559: `chr13_p chr14_p chr15_p chrX_p`

Partially PHR arms (kept): `chr5_q` 15 % in CHM13, HG002, HG00658, NA19036, HG02148 (per-end 0/15, 15/15, 15/10, 10/15); `chr19_q` 1 % in HG02559 (per-end 1/0).

### 3.3 Checkpoints recomputed

| checkpoint | quoted | recomputed | verdict |
|---|---|---|---|
| original flank Mantel 50 kb, inter | 0.524 (HG002) / 0.533 (CHM13) | 0.524258 / 0.532968; 20 kb 0.447038 / 0.443365; 10 kb 0.382884 / 0.318689 | exact |
| exact 100 kb all arms | 0.342 / 0.202 | 0.3415 (10064/10050) / 0.2016 (2416/2385) | exact |
| clean arms exact 100 kb | 0.160 / 0.101 | 0.1599 (1442/1435) / 0.1005 (516/489) | exact |
| clean arms margin 3 | 0.143 / 0.110 | 0.1433 (882/877) / 0.1101 (247/225) | exact (HiC-Pro series); places series 0.1455 / 0.1102, see D2 |
| runs of `series2` tables | — | 672/672 rows match; counts exact; rho/p/boot <5e-7 | verified |
| side shares 73.8 % / 37.7 % | — | 73.794 % / 37.661 % | exact |
| clean-arm list six genomes | — | 224/224 rows exact | verified |
| contact-free overlapping-bin sims | 0.52–0.54 CHM13 / 0.50–0.51 HG002 | CHM13 0.5318, 0.5168, 0.5438; HG002 0.5003, 0.5089, 0.5135; real_def 0.5330 / 0.5243 | exact |
| six-genome `m6b` rho | 128 rows | all within 5e-5 of our recompute | verified |
| `item3_combined` margin counts | — | 0 mismatches | verified |

### 3.4 Details of the independent recomputations used above

- Original matrices and B/W: `tables/original_stats.tsv`, `tables/original_md5.txt`; zero-contact and proportionality checks `tables/rebuild_and_zeros_check.tsv`.
- Full bridge: `tables/series_bridge.tsv` (840 rows = 2 genomes × 3 resolutions × 5 arm sets × 28 steps), `tables/series_bridge_50kb_compact.tsv`, `tables/bridge_CHM13_{50000,20000,10000}.tsv`, `tables/bridge_HG002_{...}.tsv`, `tables/bridge_vs_stored.tsv`, `tables/attrition_50kb.tsv`.
- Side shares: `tables/side_shares_check.tsv` (all resolutions and arm sets 0/3/4).
- Clean arms: `tables/clean_arms_check.tsv`.
- Simulation checkpoint: `tables/sim_mantel_check.tsv` (all 30 stored step-2 matrices; exact agreement with `step2_mantel_inter.tsv`).
- Six genomes: `tables/six_genomes_check.tsv` (windows 0–100 kb and 100–600 kb, margins 0,1,2,3,9, arm sets all/main/noXY).

### 3.5 Discrepancies found

1. **`FINAL_TABLE.md` §B parenthetical 20/10 kb clean-arm values are wrong.** It states `series2_*_a3.tsv` exact-window all pairs: CHM13 0.115 (20 kb) and 0.117 (10 kb); HG002 0.158 and 0.158. The stored tables and our independent recomputation give CHM13 **0.1090** (514 wt) and **0.1061** (516 wt), HG002 **0.1595** (1434 wt) and **0.1642** (1432 wt). The quoted numbers do not appear in any `ex_all` row of the stored series tables; they should not be used.
2. **Two coordinate conventions give slightly different six-genome / clean-arm numbers.** `series2` (and our bridge) uses **HiC-Pro positions** from `pairs_flank_<G>.v3.tsv.gz` for exact-window membership; `m6b.tsv` / `step3_m6_mantel.tsv` / FINAL_TABLE §E use **re-aligned places** (`places.tsv.gz` distances). At 50 kb clean margin 3: CHM13 0.1101 (247 pairs) vs 0.1102 (247); HG002 **0.1433 (882 pairs)** vs **0.1455 (884 pairs)**. The same ~0.002 offset appears at margin 1/2/9 (HG002 clean: 0.1355/0.1420/0.1148 vs 0.1379/0.1443/0.1178). `FINAL_TABLE.md` mixes them: §B main table says 0.143 for HG002 margin 3 while §E says 0.146; `REPLY.md` uses 0.143 and 0.146 in different places. The difference is at most a few contacts shifting across the window edge after re-alignment (HG002 clean margin 0: 1062 HiC-Pro vs 1064 places; margin 3: 882 vs 884). A single convention must be chosen for the manuscript.
3. **`FINDINGS.md` PHR-side pair counts:** it quotes 6,699 CHM13 / 11,417 HG002 PHR-side pairs at 50 kb. Our count from `pairs_flank_<G>.v3.tsv.gz` (position-level, all pairs in the bin-set universe) is **6,700** / **11,400** (1 / 17 fewer; <0.2 %); with finite 50 kb balance weights the counts are 6,588 / 10,796. The weight shares match exactly (73.794 / 37.661 %), so this is a count-universe/version detail (likely an earlier pairs file or finite-weight subset), not a coordinate error.
4. **`windows.tsv` column names are misleading.** `phr_start`/`phr_end` in `data_fb/{G}.windows.tsv` span **1 Mb** around `edge` (the read-search window), not the 100 kb flank used in the contact analysis. The bridge scripts ignore them and recompute the 100 kb flank from `edge`; anyone using the columns as 100 kb flank bounds will be wrong by 10×. All numbers in this report use `edge ± 100 kb` (clamped to chrom.sizes), which reproduces all stored tables.
5. **`fb_series.py` hard-codes `/tmp/fb/armsets_phrflank.tsv`** for arm sets ≥ 3 (not read from its CLI arguments). The content used matches the repo copy (`42026971…`), so results stand, but reproduction depends on a temporary path outside the repo.
6. **Paper B/W values 0.0013 and 0.028 are `run/all` (not inter) values.** 0.0013 = HG002 20 kb flank B/W all pairs including same-chromosome haplotype pairs (inter = 0.01538); 0.028 = HG002 20 kb PHR B/W all (inter = 0.05581). Both reconstructed from the stored matrices/tables; the 0.0013 row was independently recomputed. The difference between all and inter is dominated by same-arm haplotype pairs (up to 1.0 contact), which inflate `within` and lower B/W all by ~8× in HG002.
7. **`pggb_clean28` vs `pggb_final33`:** 50 kb contact matrices are identical, but `pggb_clean28` has a different arm distance matrix (hence different `global_test` values) and different 20/10 kb contact matrices (older Nov 28 run). Only `pggb_final33` reproduces the published checkpoints.
8. **Degenerate bootstrap intervals:** in stored `series2` tables, 54 bootstrap lower and 54 upper entries are `nan` on sparse rows (16–28 pairs) because NaN resamples propagate through `np.percentile`; our independent script filters non-finite resamples and gives finite intervals there. No row with ≥100 pairs is affected.
9. **`m6b`/`step3` vs `series2` arm-set labels:** `armset=2` (no acrocentric p + no X/Y) and `armset=4` (clean + no Xq/Yq) are identical for CHM13 and HG002; they should not be counted as two independent checks. The clean arm set (`armset=3`) excludes acrocentric p and Xp (and Yp/Yq in HG002) but keeps chrX_q; dropping chrX_q (armset 4) lowers clean exact-window rho from 0.1005 → 0.0796 (CHM13) and 0.1599 → 0.1376 (HG002).
10. **PHR-side overhang remains large on clean arms** (87.4 / 72.8 % weight); the `FINAL_TABLE` clean-arm published-bin row (0.484 / 0.412) is not a “clean sequence” statistic, only a clean-*arm* statistic. This is not an arithmetic error but a substantive interpretation point: the exact-window row is the one that removes PHR sequence.

---

## 4. Quantification

### 4.1 PHR-side vs genuinely outside sequence

At 50 kb (position-level definitions; weight shares from `tables/side_shares_check.tsv`):

| set | genome | finite pairs | exact in+in pairs (weight %) | PHR-side pairs (weight %) | far-only pairs | rho PHR-side | rho exact in+in | rho no-PHR |
|---|---|---|---|---|---|---|---|---|
| all | CHM13 | 12369 | 2385 (13.35 %) | 6588 (73.79 %) | 3396 | 0.5649 | 0.2016 | 0.1993 |
| all | HG002 | 28656 | 10050 (35.15 %) | 10796 (37.66 %) | 7810 | 0.5200 | 0.3415 | 0.3471 |
| clean | CHM13 | 7009 | 489 (9.16 %) | 6367 (87.41 %) | 153 | 0.5130 | 0.1005 | 0.1047 |
| clean | HG002 | 8078 | 1435 (18.77 %) | 6015 (72.78 %) | 628 | 0.3791 | 0.1599 | 0.2010 |
| clean noXY | CHM13 | 6978 | 482 (9.06 %) | 6346 (87.55 %) | 150 | 0.4979 | 0.0796 | 0.0816 |
| clean noXY | HG002 | 8033 | 1419 (18.62 %) | 5991 (72.96 %) | 623 | 0.3703 | 0.1376 | 0.1826 |

The `far-only` column = finite pairs minus exact and PHR-side (these are pairs with a mate in the far-side overhang bin and neither mate inside the window nor PHR-side). At 20 and 10 kb the PHR-side weight share falls (all arms: CHM13 57.7 → 42.6 %, HG002 24.3 → 12.1 %; clean arms: CHM13 74.4 → 58.7 %, HG002 53.1 → 28.1 %), paralleling the drop in published-bin rho.

### 4.2 Haplotype and reference differences (`tables/haplotype_reference.tsv`)

- CHM13 is haploid: 38 labels = 38 arms, 688 inter pairs, 50 kb rho 0.5330. HG002 is diploid: 77 haplotype labels collapse to 41 arms (36 arms with 2 copies, 5 single-copy arms `chr20_q, chrX_p, chrX_q, chrY_p, chrY_q`), 803 inter pairs, rho 0.5243.
- HG002 haplotype-specific 50 kb arm matrices (collapsing only one haplotype's labels): maternal 38 arms / 688 pairs, rho **0.4441**; paternal 39 arms / 725 pairs, rho **0.4271**. The published collapsed 41-arm matrix (0.5243) averages over all haplotype combinations (4 per two-copy pair); averaging raises the rank correlation by reducing single-haplotype noise. Maternal and paternal arm-matrix cells over the 36 shared arms (630 cells) correlate only Spearman **0.535**, i.e. the two haplotype maps differ substantially.
- Excluding the five single-copy arms from the 50 kb exact-window all-arm matrix changes rho from 0.3415 to 0.3327 (616/803 pairs), a −0.009 change; the 0.52 vs 0.53 CHM13–HG002 difference is not driven by single-copy arms.
- CHM13 vs HG002 50 kb contact cells over the 688 shared inter-chromosomal arm pairs correlate Spearman **0.575** (both use the same similarity matrix; the rho difference 0.533 vs 0.524 comes from the contact matrices).
- `B/W all` vs `B/W inter` at 50 kb: CHM13 0.05665 vs 0.05799 (haploid, only 15 same-chromosome p/q pairs dropped); HG002 0.002144 vs 0.01832 (96 same-chromosome label pairs dropped, dominated by the two haplotypes of one arm). At 20 kb HG002 `run/all` = 0.001300 is the published 0.0013.

### 4.3 Per-arm influence (leave-one-arm-out; `tables/influence_loo.tsv`, `tables/influence_summary.tsv`)

| genome | state | full rho | LOO min–max | LOO sd | largest single-arm effects |
|---|---|---|---|---|---|
| CHM13 | published bins, all arms | 0.5330 | 0.5124–0.5560 | 0.012 | largest LOO change: drop chr12_q → 0.556, chr4_p → 0.556, chr16_q → 0.512 |
| CHM13 | exact window, all arms | 0.2016 | 0.1753–0.2290 | 0.011 | drop chr9_q → 0.229, chr19_p → 0.175, chr22_q → 0.222 |
| CHM13 | exact window, clean | 0.1005 | 0.0731–0.1340 | 0.012 | drop chr9_q → 0.134, chr19_p → 0.073, chr22_q → 0.127 |
| CHM13 | exact margin 3, clean | 0.1101 | 0.0775–0.1386 | 0.013 | drop chr19_p → 0.078, chr9_q → 0.139, chr16_q → 0.086 |
| HG002 | published bins, all arms | 0.5243 | 0.5053–0.5559 | 0.013 | drop chr10_p → 0.556, chr4_p → 0.551, chr12_q → 0.550 |
| HG002 | exact window, all arms | 0.3415 | 0.3185–0.3807 | 0.014 | drop chr10_p → 0.381, chr8_p → 0.369, chr2_q → 0.319 |
| HG002 | exact window, clean | 0.1599 | 0.1321–0.1964 | 0.016 | drop chr6_q → 0.196, chr8_p → 0.196, chr7_q → 0.132 |
| HG002 | exact margin 3, clean | 0.1433 | 0.1134–0.1758 | 0.015 | drop chr6_q → 0.176, chr7_q → 0.113, chr8_p → 0.171 |

No single arm drives the clean-arm exact-window or margin-3 association: dropping the most influential arm shifts rho by at most 0.037, and all LOO values remain positive on clean arms (CHM13 0.073–0.139, HG002 0.113–0.196). On the exact-window all-arm matrix the largest single-arm shifts are ~0.04 (HG002 chr10_p). The top arms are not the same across the two genomes (CHM13 chr9_q/chr19_p; HG002 chr6_q/chr7_q/chr8_p), consistent with modest, distributed signal rather than one outlier arm.

### 4.4 Six-genome extension (`tables/six_genomes_check.tsv`)

Using the read-level `places.tsv.gz` tables (re-aligned distances, own edits ≤ 10, non-overlapping mates, copies removed), fixed 50 kb balance weights and the `fb_m6b` window normalisation. All 128 rows of `m6b.tsv` reproduce to <5e-5 and all `item3_combined.tsv` contact counts match exactly.

Per-genome Mantel rho, clean arms, margin 3 (486/517 arm pairs; 247–2970 contacts before weights):

| genome | 0–100 kb rho | 100–600 kb rho | contacts 0–100 kb | contacts 100–600 kb |
|---|---|---|---|---|
| CHM13 | 0.1102 | 0.1896 | 247 | 2894 |
| HG002 | 0.1455 | 0.1572 | 884 | 11523 |
| HG00658 | 0.1967 | 0.1901 | 2062 | 23030 |
| NA19036 | 0.1500 | 0.2012 | 1611 | 24481 |
| HG02148 | 0.1917 | 0.2432 | 2283 | 28819 |
| HG02559 | 0.2631 | 0.2117 | 2970 | 36558 |
| **mean of six** | **0.1762** | **0.1989** | — | — |
| **summed contacts** | **0.1945** | **0.1957** | 10057 | 127305 |

Mean / summed rho across margins (clean arms):

| margin | 0–100 kb mean / summed | 100–600 kb mean / summed |
|---|---|---|
| 0 | 0.1838 / 0.2155 | 0.2103 / 0.2137 |
| 1 | 0.1762 / 0.2010 | 0.1999 / 0.1986 |
| 2 | 0.1765 / 0.1960 | 0.1982 / 0.1951 |
| 3 | 0.1762 / 0.1945 | 0.1989 / 0.1957 |
| 9 | 0.1592 / 0.1761 | 0.1976 / 0.1973 |

No-XY clean arms: 0–100 kb mean 0.1494 / summed 0.1650 at margin 3; 100–600 kb 0.1756 / 0.1713. All arms (no clean exclusion) at margin 3: 0–100 kb mean 0.3458 / summed 0.4632; 100–600 kb 0.4023 / 0.4605. The clean-arm six-genome extension is positive in every genome at margin 3 in both windows (0.11–0.26 at 0–100 kb, 0.16–0.24 at 100–600 kb), with CHM13 the lowest and HG02559 the highest. Note that `CHM13` and `HG002` here use the places convention (0.1102 / 0.1455), so they differ slightly from the HiC-Pro series (0.1101 / 0.1433); see D2.

---

## What is established

1. The original published flank statistic is exactly reproducible and precisely defined: inter-chromosomal arm pairs (688 CHM13, 803 HG002), similarity `1 − arm Jaccard distance`, zeros included; rho 0.5330 / 0.5243 at 50 kb, 0.4434 / 0.4470 at 20 kb, 0.3187 / 0.3829 at 10 kb; B/W values and `global_test` values all reproduce; the 0.0013 / 0.028 values are all-pair B/W values.
2. The original 50 kb flank matrices are dominated by bin overhang into PHR sequence: 73.8 % / 37.7 % of weight has a PHR-side mate (all arms) and PHR-side pairs alone give rho 0.565 / 0.520; on “clean” arms the overhang is still 87.4 % / 72.8 %. The overhang share falls with resolution and explains the resolution dependence of the published rho.
3. Restricting to the exact 100 kb window (both mates inside) lowers the all-arm rho to 0.202 / 0.342 and the clean-arm rho to 0.101 / 0.160 (clean without acrocentric p and sex: 0.080 / 0.138). These values are stable across 50/20/10 kb (clean exact 0.101–0.109 CHM13, 0.160–0.164 HG002).
4. The entire sequential bridge and all stated checkpoints are independently reproduced: 672 stored `series2` rows agree on counts and to <5e-7 on rho/p/boot; clean-arm list matches 224/224 rows; side shares match to 0.001 %; contact-free overlapping-bin checks reproduce; the six-genome `m6b` tables and `item3` contact counts reproduce.
5. MAPQ ≥ 2 is the dominant pair-removing filter (82.5 % CHM13 / 97.0 % HG002 exact-window pairs lost) and brings clean-arm rho to 0.099 / 0.031; the edit≤10, no-overlap, no-copy and margin filters leave clean-arm rho in the same ~0.10 / 0.13–0.16 range (margin 9: 0.113 / 0.115; MAPQ + margin 3: 0.108 / 0.047 with 19 pairs). The copy filter removes no contacts at 50 kb.
6. No single arm drives the clean-arm result (LOO ranges ~0.07–0.14 CHM13, 0.13–0.20 HG002; largest single-arm effect ~0.037). Six-genome places-based clean-arm margin-3 rho is positive in all six genomes (mean 0.176 at 0–100 kb, 0.199 at 100–600 kb) and is not an artefact of one genome.

## What is uncertain

1. **Whether the residual clean-arm exact-window association is genuine proximity or residual misplacement.** Lane A only maps the filter response; the MAPQ filter destroys most statistical power (26 pairs in HG002 clean arms), the edit/overlap/margin filters behave close to thinning on clean arms, and no calibrated contact-free null is evaluated here. The sign and size of the residual (CHM13 ~0.10, HG002 ~0.14–0.16) require the Lane B/C comparison against contact-free simulations at identical filtering.
2. **The magnitude of the clean-arm association conditional on filter**: `ex_all` clean is 0.160 (HG002) vs margin 3 0.143 vs margin 9 0.115 (and MAPQ + margin 3 0.047 with 19 pairs); the intervals overlap zero and the point estimate depends on the filter. The data do not pin down a single effect size beyond “roughly 0.1–0.16 before MAPQ, unidentifiable after MAPQ”.
3. **Coordinate convention sensitivity:** HiC-Pro positions vs re-aligned places move a handful of contacts across the exact-window edge (HG002 clean margin 3: 882 vs 884 pairs; rho 0.1433 vs 0.1455; margin 1: 0.1355 vs 0.1379). The true uncertainty is not just Monte Carlo; the manuscript must choose one contact-position source and report it consistently.
4. **Attribution of the original rho drop between PHR-side overhang vs genuinely adjacent sequence:** the weighted shares and subset rhos are clear, but Mantel rho is not additive; we cannot state a fraction of the 0.52→0.10 change due to each component without a model that decomposes the paired matrix (Lane D).
5. **Single-reference vs haplotype aggregation:** HG002 maternal-only (0.444) and paternal-only (0.427) differ from the collapsed (0.524), and maternal/paternal contact cells correlate only 0.535; whether averaging over haplotypes is the biologically appropriate arm-level contact estimate, or one should use both separately, is a modelling choice. The same applies to single-copy arm normalisation.

## What would distinguish

1. **A calibrated contact-free simulation of the exact-window flank contacts at the same read-level filtering**: generate reads without inter-chromosomal contacts (plateau/Hi-C simulation with the real depth, lengths, error profiles, mapping alternatives and restriction fragments) and run the identical `pairs_flank`/places/MAPQ/edit/overlap/margin pipeline; compare the observed clean-arm exact-window rho and per-arm-pair contact matrix with the simulated distribution, at 50/20/10 kb and both windows. If the residual clean-arm rho sits inside the simulated distribution after matching pair counts (as the bridge already reports for CHM13 and partly for HG002) it is an artifact; if HG002 remains above the simulated distribution, a genuine component is identified. From the bridge thinning tables (not recomputed in Lane A), the contrast to test is HG002 real 0.160 vs thinned-real mean 0.083–0.090 and contact-free simulation 0.064 ± 0.031, and CHM13 real 0.100 vs simulation 0.091 ± 0.024 (thinned-real 0.074–0.078); Lane C should reproduce these at the identical filter step.
2. **Reads with unique placement** (long-read/phased molecules, unique molecular barcodes, or alignments with a single chromosome place) at the same loci: these break the similarity–mappability coupling. A clean-arm exact-window contact signal measured with uniquely placed mates, compared with the all-read estimate and with matched non-subtelomeric duplications (Lane D), separates genuine proximity from misplacement.
3. **A direct decomposition model on the same arm-pair matrices** (Lane D): simultaneous Poisson/Gaussian model with PHR-side vs exact-window exposure, arm effects and covariates, and an explicit misplacement term calibrated by simulations. This tells us whether conditioning on arm exposure removes a confounder or absorbs part of the hypothesis, and whether any residual correlation has practical identifiability.
4. **Resolution/geometric control**: exact windows at 0–100, 100–600, 600–1000 kb and different window widths, with the same filtering and contact-free null. If a genuine proximity effect exists at PHR-adjacent sequence, its distance decay should be measurable relative to the simulated baseline; if it is purely local PHR overhang/misplacement, it should vanish once the PHR-side sequence and multi-mappers are excluded.
5. **A decision on the coordinate convention** (HiC-Pro positions vs re-aligned places) and on whether to drop chrX_q from the clean set; both shift the clean HG002 rho by ~0.002–0.02 and should be fixed before any manuscript number is quoted.
