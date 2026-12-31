# Lane E — round 2: does the mouse artifact account for the original masked result?

Date: 2026-12-31. Worker: Lane E (`lunaroute/deepseek-4.1-flash`).
Writes are confined to `reconciliation/lanes/E/` (`report_r2.md`, `r2_*` tables/scripts, `work/r2_*`, appended `commands.log`).
Inputs: round-1 report/tables in this directory; `/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/`
(`b6remap/contact*`, `b6remap/nocontact/contact_*`, `satmask/contact_sat_origphr`, `HiC/hicpro/hicpro_output_<run>/hic_results/data/001/001.allValidPairs`, `subtelo_1Mb` flanks);
`/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/realdist/contact_reads/`; `B6.PanSN.fa`/`CAST.PanSN.fa`.

---

## 0. Headline

1. **Identical positive-exposure intersections change the haploid comparison.** On the same
   cells (both tables positive `hic_bins`, valid zero-contact cells retained), the haploid
   `contact_sat0.5` 20-kb correlation is **0.8792** (leptotene; 120 arm pairs) against the
   contact-free `far` control **0.7150** and `near` control **0.5720**; within pp it is
   **0.8201** vs far **0.5192** (and near pp real **0.7613** vs **0.5415**). The earlier
   statement that contact-free simulations
   reproduce the masked ~0.80 value was made on *different* pair sets (206 vs 120/187 pairs).
   At **50 kb** the intersection is only 36/54 pairs and the far control matches the real map
   (0.7302 vs 0.7180 leptotene; real 0.699–0.780 across stages). The simulations are single
   controls repeated in the stage table, not four stage-matched maps.
2. **The zero-exposure bug materially changed the raw-subset conclusion.** Dropping the
   114/319 arm pairs with zero retained-bin exposure (five shared p arms: chr16_p, chr3_p,
   chr5_p, chr6_p, chr8_p) and retaining valid zero-contact cells changes `bin50keep`
   raw-rate Mantel rho from **0.275–0.345** to **0.674–0.739** (all_319 universe) and
   `bin50keep_same_direction` from about zero to **0.112–0.339** (p=5.8e-2 to 1e-4;
   24–60 nonzero pairs). The masked raw-rate association is therefore **not weak**, and the
   same-direction subset is **not flat**; it remains much smaller than the opposite-direction
   subset (0.69–0.75).
3. **Diploid supporting molecules for the published masked cells were recovered.** Across the
   eight `001.allValidPairs` files (150.8–263.6 M coordinate-deduplicated pairs each), the 15
   selected target cells have **397,847** PHR–PHR reads in all bins and **3,393** in
   sat050-retained bins (281–617 per run), spanning all 15 cells (18–924 retained reads per
   cell across runs). The raw retained-read rate over all 318 positive-exposure masked cells
   correlates with similarity (rho 0.7716–0.8247), but this is carried by
   **opposite-telomere-direction** reads (rho 0.7815–0.8287); the ligation-like
   **same-direction** subset has rho **0.0338–0.1975** (p 0.16–0.28 in three stages, 0.0006
   in diplotene; only 110–175 reads, 20–41 nonzero cells).
4. **The target masked molecules have an artifact-like direction/cut/placement signature.**
   Across the 3,393 retained target reads, same telomere direction is **0.80%** (pp 0.08%,
   pq 1.18%, qq 1.32%) versus ~50% expected for random ligation; only **23/3,393 (0.68%)**
   are both same-direction and within 1 kb of a GATC; 97.4% have diploid min MAPQ ≤1; and
   52.3% reappear in the haploid PHR remap with only **15.6% same arm pair**, **0.11%**
   “certain” (`extra_edits ≥3`, own ≤10), 0 strict, and mean `extra_edits` 0.028.
   Their cut-distance distribution (≤0.5/1/2 kb: 35.4/42.3/55.4%) is also much farther from
   GATCs than ordinary controls (trans high-conf ≤1 kb 93–95%; short-cis ≤1 kb 67–78%;
   20–50 kb cis ≤1 kb 99%).
5. **A residual ligation-compatible contrast exists in adequately exposed non-target cells.**
   Requiring retained exposure ≥5 bin pairs leaves 128 cells; same-direction rho is 0.24
   (p=0.005, leptotene) and 0.25 (p=0.0036, diplotene), and ≥10 gives 0.34 (p=0.009) and
   0.32 (p=0.016), while zygotene/pachytene are not significant (p 0.085–0.124). This signal
   comes from two pp cells outside the top-contributing targets: **chr11_p–chr12_p** (363
   retained reads across runs; 76.0% same direction; 66.7% ≤1 kb; 54.3% both) and
   **chr12_p–chr18_p** (146 reads; 56.2% same direction; 59.6% ≤1 kb; 43.8% both); the
   third high-exposure cell chr11_p–chr18_p has only 2.8% same direction (996 reads). All their reads are min MAPQ ≤1, and only
   15–24% appear in the haploid PHR table (0% same arm pair among those found), so their
   status remains ambiguous and must be preserved rather than dismissed.

---

## 1. Haploid contact vs contact-free controls on identical positive-exposure intersections

Script: `scripts/r2_haploid_intersection_mantel.py`.
Tables: `tables/r2_haploid_intersection_mantel.tsv`,
`tables/r2_haploid_intersection_pairs.tsv`, `tables/r2_haploid_null_stage_check.tsv`.

For every real variant (`contact`, `contact_raw`, `contact_conv`, `contact_sat0.25/0.5/0.9`)
and matching contact-free control (`contact_far`, `contact_near`, same satellite threshold),
we restricted both tables to arm pairs with positive bin-pair exposure (`hic_bins > 0`) in
**both**, aggregated `hic_contact_norm` per arm pair by mean over sequence rows (same
definition as `haploid_null_mantel.py`), kept zero-contact pairs in the intersection, and
computed Mantel rho on 20 and 50 kb. `r2_haploid_null_stage_check.tsv` records that each
null table is reused for all four stages (`stages_reused=4`).

**20 kb, mask threshold 0.50 (pair kind = all):**

| real variant | null | stage | n common | nonzeros real / null | rho real | rho null | real full own set (n, rho) |
|---|---|---|---:|---|---:|---:|---|
| contact_sat0.5 | far_sat0.5 | leptotene | 120 | 109 / 82 | **0.8792** | 0.7150 | 206, 0.8139 |
| contact_sat0.5 | far_sat0.5 | zygotene | 120 | 115 / 82 | 0.8797 | 0.7150 | 206, 0.7976 |
| contact_sat0.5 | far_sat0.5 | pachytene | 120 | 113 / 82 | 0.8761 | 0.7150 | 206, 0.8063 |
| contact_sat0.5 | far_sat0.5 | diplotene | 120 | 109 / 82 | 0.8742 | 0.7150 | 206, 0.8044 |
| contact_sat0.5 | near_sat0.5 | leptotene | 187 | 173 / 166 | 0.8165 | 0.5720 | 206, 0.8139 |
| contact_sat0.5 | near_sat0.5 | diplotene | 187 | 174 / 166 | 0.8072 | 0.5720 | 206, 0.8044 |

Within pair kinds on these same intersections (leptotene, far / near nulls):
pp n=66 real 0.8201 vs 0.5192; pq n=48 real 0.6959 vs 0.7626;
qq n=6 real 0.6547 vs 0.6956 (near: pp n=91 real 0.7613 vs 0.5415; pq n=81 real 0.5288
vs 0.4867; qq n=15 real 0.6597 vs 0.7359). For unmasked `contact` (20 kb), the same cells
give far n=273 real 0.8780 vs 0.8028, near n=320 real 0.7974 vs 0.7436; within pp far
real 0.8371 vs 0.7966 and near real 0.8371 vs 0.8187; within pq far real 0.7017 vs
0.7832 and near real 0.5601 vs 0.5730. For `contact_sat0.9` (20 kb), far n=208 real 0.7833 vs far null 0.5123; near n=320 real
0.7631 vs near null 0.5205.

**50 kb** (all): masked sat0.5 far intersection n=36, near n=54:
real 0.7302/0.6990/0.7796/0.7796 (leptotene–diplotene) vs far 0.7180; near real
0.5443/0.4422/0.5973/0.6663 vs near 0.5359. The full real own set (65 pairs) has rho
0.5371/0.4188/0.6044/0.6602. Thus the masked real excess over the contact-free null is
clear at 20 kb (within pp, real ~0.76–0.82 vs null ~0.52–0.54), while at 50 kb the far null
is essentially matched (and the intersection has few cells). This is a **resolution- and
universe-dependent** result; it does not support a blanket statement that contact-free
misplacement reproduces the masked haploid map, nor one that masking reveals genuine
ligation.

---

## 2. Corrected raw-read subset Mantel (zero-exposure fix)

Script: `scripts/r2_raw_subset_mantel.py`.
Tables: `tables/r2_raw_subset_mantel.tsv`, `tables/r2_qq_shared_counts.tsv`.

Round 1 assigned rate 0 whenever masked exposure was 0. Five shared p arms
(chr16_p, chr3_p, chr5_p, chr6_p, chr8_p) have `keep50=0`; for `bin50keep` this affected
**114 of 319** shared arm pairs. Those structurally undefined pairs had high similarity and
zero assigned rate, dragging rho down. We drop them and retain valid zero-contact cells with
positive exposure.

`all_319` universe (20 kb, all four stages):

| subset | n pairs | leptotene | zygotene | pachytene | diplotene |
|---|---:|---:|---:|---:|---:|
| all | 319 | 0.8478 | 0.8408 | 0.8263 | 0.8498 |
| bin50keep | 205 (114 dropped) | **0.7386** | **0.7154** | **0.6740** | **0.7271** |
| bin50keep_same_direction | 205 | **0.1121** (p=0.058) | **0.2462** (p=4e-4) | **0.1332** (p=0.031) | **0.3390** (p=1e-4) |
| bin50keep_opposite_direction | 205 | 0.7534 | 0.6923 | 0.6899 | 0.7187 |
| bin50keep_near1k_same_direction | 205 | 0.1218 | 0.2212 | 0.0748 | 0.3217 |
| both_on_satellite | 319 | 0.8589 | 0.8572 | 0.8502 | 0.8544 |
| not_both_on_satellite | 319 | 0.6939 | 0.6703 | 0.5784 | 0.6528 |
| certain | 319 | 0.1730 | 0.2436 | 0.2213 | 0.2466 |

Masked-arms sensitivity (excluding the unmasked chrX_p/chrX_q/chrY_q ends; 167 kept cells)
gives bin50keep 0.7332/0.6896/0.6312/0.6917 and same-direction
0.0540/0.1771/−0.0093/0.2798. Thus the previous round-1 description of the residual as
“raw-rate rho 0.28–0.34, same-direction consistent with zero” is corrected: **the corrected
masked-bin raw rate retains a strong similarity association (0.63–0.74), and its
same-direction component is modestly positive (0.11–0.34) rather than zero**, though it
remains much weaker than the opposite-direction component and rests on 24–60 nonzero pairs.
This is the haploid 27-end raw-rate system, not the published diploid balanced matrix.

---

## 3. q–q shared counts and the 17q mismatch

`tables/r2_qq_shared_counts.tsv` lists the 15 q–q arm pairs shared by the haploid and
diploid arm universes (6 shared q arms; chrY_q is haploid-only, chr17_q diploid-only).
Total raw contacts over these 15 shared pairs are **leptotene 325, zygotene 273, pachytene
437, diplotene 461** (the dialectician's “273–461” is the zygotene–diplotene range;
leptotene is 325). Two of the four positive-similarity published q–q pairs involve
chr17_q (`chr10_q–chr17_q` sim 0.1559; `chr17_q–chr8_q` sim 0.2278), which has no haploid
PHR; the other two are `chr10_q–chr8_q` (0.1345) and `chr11_q–chrX_q` (0.0774).
The round-1 q–q observation cannot be re-tested directly in the haploid reads for two of
its four informative pairs.

---

## 4. Original diploid supporting molecules (`001.allValidPairs`)

### 4.1 Recovery and target selection

- `scripts/r2_diploid_phr_setup.py` parses the 49 PHR sequences and their 20-kb sat050 mask;
  `bins_sat50` matches the published `bins_a_sat`/`bins_b_sat` for **all 39/39 sequences**
  present in the sat050 table (10 sequences are fully masked and absent from it).
  `tables/r2_diploid_phr_intervals.tsv`.
- `scripts/r2_build_targets.py` selects **15 target cells**: all 4 positive-similarity q–q
  pairs, top 8 pp pairs by mean Spearman-rho contribution, and top 3 pq pairs by mean
  similarity×contact. `tables/r2_target_cells.tsv`.
- The `001.allValidPairs` files are sorted by `LANG=en sort -k2,2V -k3,3n -k5,5V -k6,6n`
  (`merge_valid_interactions.log`). A corrected line-bound binary search on this ordering
  reads only the 49 PHR intervals; `scripts/r2_extract_diploid_phr.py` recovers all PHR–PHR
  pairs from all 8 runs. `tables/r2_target_retained_reads.tsv` has the 3,393 retained-bin
  target molecules; per-run aggregates and extra samples are in `work/r2_phr_*`.

Target cells recovered (pooled over 8 runs; exposure is retained bin-pair product, all-bins
exposure in `r2_target_cell_summary.tsv`):

| arm pair | reason | sim | kept-bin exp | retained reads | same-dir | ≤0.5/1/2 kb | same-dir & ≤1 kb | hap-remap found / same arm |
|---|---|---:|---:|---:|---:|---|---:|---|
| chr10_p–chr14_p | pp_top | 0.715 | 2 | 246 | 0 | 68/76/81 | 0 | 65.9% / 1.2% |
| chr10_p–chr17_p | pp_top | 0.668 | 2 | 360 | 0 | 83/91/97 | 0 | 69.2% / 2.4% |
| chr13_p–chr1_p | pp_top | 0.651 | 2 | 63 | 0 | 44/49/49 | 0 | 55.6% / 0% |
| chr13_p–chr5_p | pp_top | 0.648 | 2 | 49 | 0 | 25/26/27 | 0 | 51.0% / 0% |
| chr13_p–chr8_p | pp_top | 0.679 | 2 | 37 | 0 | 23/24/24 | 0 | 51.4% / 0% |
| chr14_p–chr17_p | pp_top | 0.664 | 1 | 214 | 0 | 56/65/78 | 0 | 59.4% / 1.6% |
| chr14_p–chr9_p | pp_top | 0.648 | 2 | 224 | 0 | 63/78/82 | 0 | 58.5% / 1.5% |
| chr15_p–chr5_p | pp_top | 0.658 | 2 | 50 | 1 | 24/25/33 | 1 | 60.0% / 0% |
| chr11_q–chr7_p | pq_top | 0.030 | 6 | 425 | 8 | 202/277/411 | 5 | 52.0% / 34.8% |
| chr4_p–chr9_q | pq_top | 0.083 | 9 | 924 | 2 | 119/173/256 | 1 | 57.8% / 9.6% |
| chr7_p–chrX_q | pq_top | 0.313 | 2 | 347 | 10 | 212/227/309 | 10 | 34.3% / 22.7% |
| chr10_q–chr17_q | qq_positive | 0.156 | 2 | 18 | 3 | 14/17/18 | 3 | 0% / — |
| chr10_q–chr8_q | qq_positive | 0.134 | 14 | 287 | 3 | 175/202/281 | 3 | 37.3% / 100% |
| chr11_q–chrX_q | qq_positive | 0.077 | 12 | 105 | 0 | 64/69/96 | 0 | 13.3% / 14.3% |
| chr17_q–chr8_q | qq_positive | 0.228 | 7 | 44 | 0 | 30/36/38 | 0 | 2.3% / 0% |

chr10_q–chr17_q has only 18 retained reads across all eight runs (0 in some runs), so its
published 20-kb contact is supported by very few molecules.

### 4.2 Diploid raw-rate Mantel and direction decomposition

Script: `scripts/r2_diploid_exposure_mantel.py`; table
`tables/r2_diploid_cell_exposure_reads.tsv`, `tables/r2_diploid_raw_mantel.tsv`,
`tables/r2_diploid_exposure_threshold_mantel.tsv`.

Using our retained-bin exposure (318 positive-exposure cells, zero-contact cells retained),
raw retained reads per bin pair correlate with similarity at **0.8247 / 0.7827 / 0.7716 /
0.7855** (leptotene–diplotene; p=1e-4). Decomposed by orientation:

| subset (20 kb, 318 cells) | leptotene | zygotene | pachytene | diplotene |
|---|---:|---:|---:|---:|
| all retained reads | 0.8247 | 0.7827 | 0.7716 | 0.7855 |
| same telomere direction | **0.0338** (p=0.28) | **0.0427** (p=0.22) | **0.0558** (p=0.16) | **0.1975** (p=0.0006) |
| opposite direction | 0.8287 | 0.7876 | 0.7815 | 0.7898 |
| same strand | −0.0147 (p=0.60) | 0.0115 (p=0.42) | −0.0158 (p=0.61) | 0.0987 (p=0.042) |
| opposite strand | 0.8621 | 0.8456 | 0.8459 | 0.8475 |

The same-direction subset has only 110–175 reads and 20–41 nonzero cells. By pair kind
(leptotene): pp all 0.6035 vs same-dir −0.1348 (p=0.96), opposite 0.6024; pq all 0.8646 vs
same-dir 0.2339 (only 3 reads), opposite 0.8860; qq all 0.6393 vs same-dir 0.0994 (8 reads).

**Exposure-threshold sensitivity.** Requiring ≥5 retained bin pairs (128 cells) preserves
same-direction rho in leptotene 0.2427 (p=0.0052, 104 reads, 14 nonzero) and diplotene
0.2497 (p=0.0036, 145 reads, 16 nonzero), but not zygotene 0.1190 (p=0.088) or pachytene
0.1204 (p=0.093); opposite-direction remains 0.819–0.874. At ≥10 bin pairs (55 cells):
same-direction 0.3409 (p=0.0090, 99 reads, 9 nonzero), 0.1944 (p=0.085), 0.1637 (p=0.124),
0.3181 (p=0.016). At ≥20 (12 cells) all same-direction p≥0.083. The ≥5/≥10 residual is
driven by two non-target pp cells:

- **chr11_p–chr12_p** (similarity 0.326, retained exposure 20): **363** retained reads
  across runs, **76.0% same direction**, 66.7% ≤1 kb GATC, 54.3% both; by run same-direction
  was 68/87, 72/101, 62/78, 74/97 (78/71/79/76%).
- **chr12_p–chr18_p** (similarity 0.252, exposure 12): **146** retained reads, **56.2% same
  direction**, 59.6% ≤1 kb, 43.8% both (17/28, 17/36, 23/39, 25/43 = 61/47/59/58%).
- chr11_p–chr18_p retained 996 reads but only 2.8% same direction.

These two cells were not among the top-contributing masked pp cells (their mean
similarity×contact contribution is tiny, ~0.001); they have 100% min MAPQ ≤1 and in the
haploid remap only 15.4%/24.0% of their retained reads are found, with 0% same arm pair,
0% “certain” and mean extra edits 0.018/0.000. They remain the principal candidate for a
genuine, adequately exposed ligation-compatible contrast (subject to independent validation).

### 4.3 Direction and cut-distance signatures vs matched ordinary controls

Scripts: `scripts/r2_extract_diploid_controls.py`,
`scripts/r2_diploid_feature_analysis.py`, `scripts/r2_build_gatc_index.py`.
Tables: `tables/r2_diploid_feature_summary.tsv`, `tables/r2_cutdist_thresholds.tsv`,
`tables/r2_replicate_effects.tsv`.

Cut distance is, for each mate, distance from the 5' end in reading direction to the next
GATC in the diploid reference (validated against the haploid `contact_reads` start/stop
convention on 10 reads with matching placements: `pos = start+1` for `+`, `pos = stop` for
`-`), summed over the two mates; thresholds 0.5/1/2 kb are reported. Domain-clipped
distances (trimmed flank bounds) give the same 42.29% ≤1 kb for target retained reads.

| group | n | same dir % | same strand % | ≤0.5/1/2 kb % | notes |
|---|---:|---:|---:|---|---|
| target retained (all 15 cells) | 3,393 | **0.80** | 49.6 (by kind pp 0.08, pq 98.8, qq 1.32) | **35.4 / 42.3 / 55.4** | MAPQ≤1 97.4%, ≥10 1.36% |
| target retained pp_top | 1,243 | 0.08 | 0.08 | 31.1 / 34.9 / 37.9 | 1 same-dir ≤1 kb |
| target retained pq_top | 1,696 | 1.18 | 98.8 | 31.4 / 39.9 / 57.6 | 16 same-dir ≤1 kb |
| target retained qq_positive | 454 | 1.32 | 1.32 | 62.3 / 71.4 / 95.4 | 6 same-dir ≤1 kb |
| target all bins | 397,847 | 31.5 | 31.9 | 0.93 / 1.21 / 1.73 | satellite-rich bins |
| other PHR sample | 160,000 | 27.8 | 28.1 | 1.57 / 1.97 / 2.62 | non-target PHR |
| trans, full sample, MAPQ≥10 | 253,355 | — | **48.6** | sample 83.0 / 93.2 / 96.8 (10–19), 83.7 / 95.5 / 98.9 (≥20) | ++/+-/-+/-- 24.5/25.5/25.9/24.1% |
| trans, full sample, MAPQ≤1 | 1,582,928 | — | 30.3 | sample 74.5 / 84.3 / 91.8 | ++ 15.0, +- 34.7, -+ 35.0, -- 15.2% |
| short-cis 1–20 kb, MAPQ≥10 | 1,124,219 | — | **0.89** | sample 62.0 / 75.0 / 90.2 (10–19), 53.7 / 67.0 / 86.8 (≥20) | inward 98.65%, outward 0.45%, ff/rr 0.44/0.45% |
| short-cis 1–20 kb, MAPQ≤1 | 641,739 | — | 1.28 | 64.5 / 76.6 / 89.9 | inward 97.58% |
| cis 20–50 kb, MAPQ≥10 | 11,900 | — | **48.8** | 85.6 / 99.4 / 99.8 (10–19), 83.3 / 99.3 / 99.8 (≥20) | inward 24.8, outward 26.4, ff/rr 24.3/24.4% |

Controls were sampled from 30 random 20k-line chunks per run on the 39 main chromosomes,
excluding all PHR windows; full-sample counts give the direction percentages, while
cut-distance percentages use the stratified reservoir sample (`work/r2_controls_sample_*`).
The short-cis 1–20 kb group is dominated by inward, opposite-strand pairs (the signature of
uncut/self-ligation fragments), while 20–50 kb cis and high-confidence trans pairs are
~50% same-stranded with roughly equal orientation classes (ligation-like). Target retained
PHR molecules have a very low same-telomere-direction fraction (0.8%), only 23/3,393 both
same-direction and ≤1 kb GATC, and their cut distances are farther from GATC than any
control. This is the artifact-like signature: the supporting molecules are not
ligation-compatible by the Lane E rule, and the few that are are concentrated in the two
high-exposure non-target pp cells above.

**Placement alternatives (haploid remap join).** `scripts/r2_target_haploid_join.py`;
`tables/r2_target_retained_haploid_join.tsv`, `r2_target_haploid_join_summary.tsv`.
Of the 3,393 retained target reads, 1,774 (52.3%) are in the haploid PHR contact table;
among them only **15.6%** have the same arm pair, **0.11%** (2/1,774) are “certain” and 0
strict, mean `extra_edits` 0.028, and haploid same telomere direction 0.9% (16/1,774).
Only 3/1,774 (0.17%) have both mates classified on minor satellite by the Lane E 11-mer
rule (expected because retained bins exclude ≥50% satellite bins; this is “not both
satellite” ≠ “both non-satellite”); no read shows same repeat-unit strand. By reason:
pp_top found 62.6%, same arm 1.5%, certain 0%; pq_top found 51.5%, same arm 17.7%, certain
0.11%; qq_positive found 26.9%, same arm 89.3%, certain 0.82%, mean extra edits 0.336.

**Replicate effects.** `tables/r2_replicate_effects.tsv` gives per-run metrics. Retained
target read counts per run are 281, 352, 475, 617, 332, 440, 367, 529 (leptotene_rep1 →
diplotene_rep2); same-direction percentages are 0.36, 0.57, 1.05, 0.49, 0.60, 0.91, 2.72,
0.00%; ≤1 kb GATC percentages are 51.6, 51.7, 36.0, 27.9, 44.6, 48.2, 55.9, 37.8%.
Matched-control per-run ranges are consistent: trans MAPQ≥10 same-strand 47.0–49.6% and
≤1 kb 87.2–97.9%; short-cis (1–20 kb) MAPQ≥10 same-strand 0.38–2.46% and ≤1 kb
62.8–75.9%. The target direction signature is therefore union across replicates, not
one-run driven; its cut-distance fraction varies moderately by run (27.9–55.9% ≤1 kb) but
stays below the matched controls.

**Duplicates.** `scripts/r2_duplicates_check.py`, `tables/r2_duplicates_check.tsv`.
`001.allValidPairs` is post-`RM_DUP=1`: the HiC-Pro merge log shows an awk deduplication on
`chr1,chr2,pos1,pos2` before writing the file, and 100,000 random sampled rows per run show
**zero** duplicate read IDs, duplicate position pairs, or position+strand duplicates.
Therefore target-vs-control duplicate rates cannot be recovered from these final files;
library-wide duplicate-removal counts before this step are not retained in the available
diploid logs (the round-1 duplicate removal percentages 21.5–42.0% came from the haploid
HiC-Pro statistics, not these diploid files).

---

## 5. Corrections to round-1 wording carried into this report

- Use “67 contacts met our combined placement, satellite and cut-site criteria; 35 had the
  same direction, too few for a reliable arm-level test” rather than “only 67 can be
  ligations”.
- “Not both satellite” does not mean “both non-satellite”; the retained-bin reads are
  non-satellite at the 20-kb bin level, while read-level 11-mer classification finds only 3
  of 1,774 haploid-matched retained reads with both mates on minor satellite.
- The simulation calibrates the ~50% random-ligation direction expectation, not the
  absolute cut-site sensitivity of this DpnII library; the 0.5/1/2-kb cut-distance
  fractions are reported above as a separate empirical sensitivity, not an absolute
  expectation.
- The 20-kb masked correlation is composition-sensitive (pooled 0.80 vs within-kind
  0.49/0.47/0.55 pp/pq/qq in round 1; ≥5 bin pairs gives 26 pairs and rho 0.537; 50-kb
  masked values were 0.113–0.299 on 77 published diploid pairs). These are sensitivity
  diagnostics, not a quantified inflation mechanism.
- q–q shared raw counts are leptotene 325, zygotene 273, pachytene 437, diplotene 461
  (`r2_qq_shared_counts.tsv`); two of the four positive-similarity published q–q pairs
  involve chr17_q, absent from the haploid PHR set.
- The corrected raw-subset Mantel (`r2_raw_subset_mantel.tsv`) supersedes round-1
  `tables/raw_subset_mantel.tsv`: the bin50keep rho is 0.674–0.739, not 0.275–0.345, and
  same-direction is 0.11–0.34, not a flat negative-to-zero range.

---

## 6. Deliverable table index (round 2)

- `tables/r2_haploid_intersection_mantel.tsv` — real vs contact-free haploid Mantel on identical positive-exposure intersections (20/50 kb; all/pp/pq/qq; 384 rows).
- `tables/r2_haploid_intersection_pairs.tsv` — per-arm-pair real/null contacts and exposures on each intersection.
- `tables/r2_haploid_null_stage_check.tsv` — null table reuse across stages.
- `tables/r2_raw_subset_mantel.tsv` — corrected raw-read subsets with zero-exposure pairs dropped (128 rows).
- `tables/r2_qq_shared_counts.tsv` — 15 shared q–q pairs and stage counts.
- `tables/r2_diploid_phr_intervals.tsv` — 49 diploid PHR intervals, sat050 bin counts, cross-check.
- `tables/r2_target_cells.tsv` — all 344 arm pairs with similarity, sat050 contacts, contributions, selected target flags.
- `tables/r2_diploid_cell_exposure_reads.tsv` — arm pair × stage reads, same-direction counts and exposures.
- `tables/r2_diploid_raw_mantel.tsv` — diploid raw-rate Mantel by subset/pair kind (128 rows).
- `tables/r2_diploid_exposure_threshold_mantel.tsv` — exposure threshold sensitivity (468 rows).
- `tables/r2_target_retained_reads.tsv` — 3,393 retained target molecules with cut distances and flags.
- `tables/r2_target_cell_support_by_run.tsv` — per run × target cell × subset counts.
- `tables/r2_target_cell_summary.tsv` — target cell summary across 8 runs + haploid join.
- `tables/r2_target_retained_haploid_join.tsv` — per retained read haploid remap join.
- `tables/r2_target_haploid_join_summary.tsv` — pooled/per-run haploid join summary.
- `tables/r2_diploid_feature_summary.tsv` — target vs matched control direction/cut features (per run and pooled, 369 rows).
- `tables/r2_cutdist_thresholds.tsv` — long-format 0.5/1/2-kb cut-distance threshold table.
- `tables/r2_replicate_effects.tsv` — per-run target vs matched controls.
- `tables/r2_extra_exposed_cell_reads.tsv`, `r2_extra_exposed_cell_summary.tsv`, `r2_extra_exposed_cell_haploid_join.tsv` — chr11_p–chr12_p / chr12_p–chr18_p / chr11_p–chr18_p recovered molecules.
- `tables/r2_duplicates_check.tsv` — duplicate audit.
- `tables/r2_corrections_summary.tsv` — round-1 → round-2 corrected values.

Scripts (all under `scripts/`): `r2_haploid_intersection_mantel.py`,
`r2_raw_subset_mantel.py`, `r2_diploid_phr_setup.py`, `r2_build_targets.py`,
`r2_extract_diploid_phr.py`, `r2_extract_diploid_controls.py`, `r2_build_gatc_index.py`,
`r2_diploid_exposure_mantel.py`, `r2_diploid_exposure_threshold_mantel.py`,
`r2_diploid_feature_analysis.py`, `r2_target_haploid_join.py`,
`r2_extract_exposed_extra.py`, `r2_duplicates_check.py`, `r2_build_summary_tables.py`.
Commands appended to `commands.log`.

---

## What this establishes

- On **identical positive-exposure intersections** the haploid `contact_sat0.5` map at
  20 kb retains a real excess over both contact-free controls (real 0.879 vs far 0.715 /
  near 0.572; within pp 0.820 vs 0.519/0.542), while at 50 kb the far control matches the
  real map (0.730 vs 0.718; 36 pairs). The earlier unmatched comparison is replaced by this
  resolution-dependent result.
- The zero-exposure correction changes the haploid raw-subset result materially:
  `bin50keep` rho is 0.674–0.739 (not 0.275–0.345), and the same-direction subset is
  0.11–0.34 (not flat), though it remains much weaker than opposite-direction (0.69–0.75).
- The published diploid 20-kb sat050 association is present in raw retained-bin reads
  (rho 0.772–0.825), but it is carried by **opposite telomere direction** reads
  (0.782–0.829); the ligation-like same-direction subset has rho 0.034–0.198
  (110–175 reads). At retained exposure ≥5 bin pairs a modest same-direction signal
  persists in leptotene/diplotene (rho 0.24–0.25, p 0.0036–0.005), driven by
  chr11_p–chr12_p (363 reads, 76% same-direction) and chr12_p–chr18_p (146 reads, 56%).
- The 3,393 target retained molecules have an artifact-like signature: 0.80% same telomere
  direction, 23/3,393 same-direction and ≤1 kb GATC, 97.4% diploid MAPQ ≤1, 52.3% found in
  the haploid PHR remap with only 15.6% same arm and 0.11% “certain”, and cut-distance
  fractions far below matched ordinary trans/short-cis controls.
- The diploid `allValidPairs` files are post-`RM_DUP=1`; no duplicate coordinates/read IDs
  persist in 100k sampled rows per run, so duplicate rates cannot distinguish target from
  control in these final files.

## What remains uncertain

- The exact interpretation of the 20-kb masked excess over the contact-free null on
  identical cells (real > null) vs the 50-kb match (real ≈ far null). The simulation is
  cis-only and single-stage; it does not model ordinary trans background, and its
  near/far controls are not independent stage-matched libraries.
- Whether the two adequately exposed, ligation-compatible pp cells (chr11_p–chr12_p,
  chr12_p–chr18_p) reflect genuine proximity or an unusual mapping/sequence-homology
  artifact: they have 100% min MAPQ ≤1, only 15–24% of retained reads appear in the haploid
  PHR remap (0% same arm pair, 0% “certain”), and their similarity (0.326/0.252) is only
  moderate; they are not among the top-contributing masked cells and do not drive the
  published 0.80 pooled Frobenius/Spearman result, but they must be preserved as a possible
  residual real signal.
- The cause of the high opposite-direction raw retained-read correlation: these molecules
  are almost all low-MAPQ, largely across chromosomes, and only 3/1,774 haploid-matched
  reads have both mates on minor satellite; the retained bins are non-satellite by the
  50% 20-kb-bin definition, so the minor-satellite explanation from round 1 is not directly
  demonstrated for the retained cells. Alternative placements and reference-array
  orientation remain the leading explanations, but the exact mapping artifact is not
  resolved.
- q–q inference in the haploid system remains incomplete: two of the four positive-similarity
  published q–q pairs involve chr17_q, absent from the haploid PHR set; the diploid q–q
  retained reads are few (18–924 per target cell; chr10_q–chr17_q only 18 across all runs),
  and the shared haploid q–q raw counts are only 325/273/437/461.
- Duplicate removal cannot be measured target-specifically from the post-dedup
  `allValidPairs` files; a pre-dedup molecule-level comparison would require the removed
  intermediate `.bwt2pairs.validPairs` (not retained).
- The cut-distance sensitivity is a sequence-distance diagnostic, not a calibrated
  restriction-fragment library model; the domain-clipped and genome-wide values agree at
  1 kb for the target retained reads, but absolute cut-site expectations for this library
  remain uncalibrated.
