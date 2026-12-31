# Lane A — round 2: where does the residual reside?

**Worker:** Lane A (worker) · 2026-12-31 · all outputs written under `reconciliation/lanes/A/` only; no `submission/` or `response/` edits, no git operations.
**Data:** `/home/erikg/phrs`, `/moosefs/guarracino/HPRCv2/PHR_III/`.
**Round-2 convention:** `simhic_final33/realdist/neighbours/{G}.places.tsv.gz` (re-aligned read midpoints; contacts between different chromosomes with own edits ≤10, non-overlapping mates and copies removed), the 5-Mb PHR exclusions, and the fixed final33 arm similarity `1 − D`. This is the **places convention**; round-1 HiC-Pro-position values are used only in the boundary reconciliation (§3.5) and are reproduced there to machine precision.
**Reproduce with:** `scripts/r2_01_arm_pair_rows.py` → `r2_02_stratum_summary.py` → `r2_03_armset_sensitivity.py` → `r2_04_boundary_reconcile.py` → `r2_05_validate.py`; exact commands appended to `commands.log`, logs `r2_logs_01..05.txt`.

## 0. Short summary

- **Row deliverable.** `tables/r2_armpair_rows.tsv` gives the same eligible clean-arm inter-chromosomal arm-pair rows for all three distance windows: 9,030 rows = 3,010 rows per window (CHM13 486, HG002 517, HG00658 517, NA19036 456, HG02148 517, HG02559 517 pairs). Each row carries similarity, `n_ends_a/b`, `end_pair_exposure`, placed read-end exposures, counts by **direction** (same/opposite telomere direction), **MAPQ** (0, 1, ≥2), **margin** (0, 1, 2, 3–8, 9 and cumulative ≥1/2/3/9), the joint margin≥3 × direction × MAPQ cells, the fb_m6b weighted matrix value and zero flags.
- **No near-specific excess at 0–100 kb.** On clean arms the six-genome mean weighted Mantel rho is **0.184 (0–100 kb) / 0.210 (100–600 kb) / 0.123 (600–1000 kb)** for all contacts, and **0.176 / 0.199 / 0.117** for margin ≥3. The 0–100 kb association is not higher than the 100–600 kb association for all contacts, margin ≥3, same-direction contacts or the well-placed (MAPQ ≥1) same-direction subset (0–2 of 6 genomes); only the opposite-direction margin-≥3 subset is nominally higher at 0–100 kb in 4/6 genomes, while its six-genome mean is still lower (0.176 vs 0.190). 100–600 kb is higher than 600–1000 kb in 5–6 of 6 genomes. The same ordering holds for summed-contact matrices (0.215 / 0.214 / 0.117 overall; 0.195 / 0.196 / 0.112 at margin ≥3), raw-count rho, nonzero-only rho and exposure-adjusted top/low class rate ratios (mean 1.98 / 1.81 / 1.55).
- **Well-placed ligation-compatible contacts are not enriched near the PHR.** Using `same_direction=1` (same telomere direction, the "ligation-like" direction of the mouse orientation analysis) with margin ≥3 and MAPQ ≥1, the six-genome mean rho is **0.098 (0–100 kb) / 0.188 (100–600 kb) / 0.125 (600–1000 kb)**; the opposite-direction subset is **0.164 / 0.179 / 0.105**. At 0–100 kb the same-direction subset is lower than the opposite-direction subset (mean 0.124 vs 0.176 at margin ≥3), and is positive in only 5 of 6 genomes. With the stricter MAPQ ≥2 + margin ≥3 subset (471 contacts total, dominated by CHM13) the mean is 0.076 / 0.128 / 0.041 overall, and 0.049 / 0.119 / 0.059 for same-direction contacts.
- **HG002 resolves B's MAPQ ≥1 discrepancy, but it is genome-specific.** In HG002 clean arms at 0–100 kb with margin ≥3, the places universe has 879 finite-weight contacts: **399 MAPQ=0** with rho **0.189** and **480 MAPQ≥1** with rho **0.077** (unweighted counts 402 and 482). The 399 MAPQ=0 contacts are mostly **margin 9 (332/402, 82.6%)**, so MAPQ=0 reflects ambiguity not captured by the chromosome-level extra-edit margin (e.g. within-chromosome/homolog or repeat ambiguity), not chromosome-level ambiguity. The other five genomes do not show a MAPQ=0 excess at 0–100 kb (mean margin≥3 rho 0.126 vs 0.174 for MAPQ=0 vs MAPQ≥1; all six: 0.136 vs 0.158; all-six at 100–600 kb 0.203 vs 0.188, at 600–1000 kb 0.108 vs 0.121).
- **Boundary reconciliation by read ID.** Exactly 8 matched reads change exact-100-kb membership between HiC-Pro positions and re-aligned places distances (CHM13 2, HG002 6; all are top-similarity arm pairs). For clean arms only two HG002 reads change, both entering the window under places (`chr16_q–chr9_q`, `chr22_q–chr19_q`; margin 9, same direction, MAPQ 1). They move HG002 clean margin-3 from **882 pairs / rho 0.143344** (HiC-Pro, round 1) to **884 contacts / 0.145532** (places). CHM13 clean counts and rho are unchanged (<7e-5); HiC-Pro recomputation matches `series_bridge.tsv` exactly (0 differences in all 20 genome × arm-set × margin rows).
- **Xq and partial-overlap sensitivity.** Removing chrX_q/chrY_q lowers the 0–100 kb clean rho (six-genome mean −0.031 overall, −0.027 at margin ≥3); removing chr5_q (or all partial-overlap arms) changes it only slightly (mean +0.006 / +0.004 overall; +0.008 / +0.006 for all partial arms). The partial-overlap arms do not explain the residual.
- **Corrections.** The round-1 opening summary reversed the clean-arm definition; the "fixed 25 kb" overhang is wrong (edge modulo 50 kb controls it; example CHM13 chr11_p 36,736 bp PHR-side overhang); the HG002 margin-3 contrast is confirmed with exact numbers; the round-2 convention is places and the difference from HiC-Pro is reconciled; the simulation-overlap decision rule is explicitly not used.
- **Interpretation under the dialectician's rule.** The near window (0–100 kb) shows no excess among well-placed ligation-compatible contacts; the association is present across all three windows, strongest at 100–600 kb and still positive at 600–1000 kb, and in HG002 the near residual is concentrated in MAPQ=0 contacts. This pattern favors distance-invariant / ambiguity-specific alternatives to PHR-local physical proximity. It does **not** show the residual is zero or entirely artifactual; the residual must still be compared with C's calibrated similarity-neutral trans-background model.

---

## 1. Corrections to the round-1 report

1. **"Clean" arms were defined backwards in the round-1 opening summary.** Clean arms are the arms **retained after excluding** arms whose exact 100-kb flank is 100% PHR in the 5-Mb call (`excluded_100pct=1`). The excluded and partial-overlap arms are:

| genome | clean arms | arms excluded (100% PHR flank) | partial-overlap arms kept in clean (`cov_pct` >0, <100) |
|---|---:|---|---|
| CHM13 | 32 | chr13_p, chr14_p, chr15_p, chr21_p, chr22_p, chrX_p | chr5_q (15%) |
| HG002 | 33 | chr13_p, chr14_p, chr15_p, chr21_p, chr22_p, chrX_p, chrY_p, chrY_q | chr5_q (15% in one end, 0% in the other) |
| HG00658 | 33 | chr15_p, chrX_p, chrY_p, chrY_q | chr5_q (15% both ends) |
| NA19036 | 31 | chr13_p, chr14_p, chrX_p | chr5_q (15% / 10%) |
| HG02148 | 33 | chr14_p, chr21_p, chr22_p, chrX_p | chr5_q (10% / 15%) |
| HG02559 | 33 | chr13_p, chr14_p, chr15_p, chrX_p | chr19_q (1.25% / 0%) |

`chrX_q` remains in every clean set; `chrX_p` is excluded in every genome. The round-1 §2.2 table header already stated the correct exclusion rule; only the opening-summary phrase was reversed. The sensitivity of the 0–100 kb results to Xq and partial-overlap arms is in §3.4.

The dialectician's quoted "dropping 5q gives 0.100/0.189" reproduces Lane C's `clean_arms_all` → `clean_arms_no_partial_PHR` values, which use the **HiC-Pro unfiltered `ex_all` universe** (all 516/1,442 exact-window pairs, including unreadable pairs): our recomputation gives 0.100546 → 0.100009 (CHM13) and 0.159855 → 0.188608 (HG002), matching `C/tables/cleanarm_sensitivity.tsv` to 4.7e-7 (its 6-decimal printing). Under the round-2 **places base-filtered** convention the corresponding clean → no-5q values are 0.100474 → 0.104794 (CHM13) and 0.132799 → 0.154997 (HG002). The direction of the 5q effect is the same (small increase), but the values differ because of the read-level filter and the 2-contact re-alignment boundary; do not mix the two conventions.

2. **The overhang of the published 50-kb bin set is not a fixed 25 kb per side.** Three 50-kb bins cover the 100-kb flank, so the two overhangs sum to 50 kb, but each depends on where `edge` falls modulo 50 kb:
   - p arm (flank `[edge, edge+100kb)`): PHR-side overhang = `edge − floor(edge/50kb)·50kb = edge mod 50,000`; far-side overhang = `50,000 − PHR-side`.
   - q arm (flank `[edge−100kb, edge)`): PHR-side overhang = `ceil(edge/50kb)·50kb − edge = (−edge) mod 50,000`; far-side = `50,000 − PHR-side`.

   Example: CHM13 `chr11_p` flank starts at `edge=236,736`, so the PHR-side overhang is **36,736 bp** and the far-side overhang is 13,264 bp. Across all 381 ends of the six genomes the PHR-side overhang ranges **228–49,838 bp** (per-genome medians 21.8–24.7 kb) and the far-side overhang **162–49,772 bp** (medians 25.3–28.2 kb); no end has zero overhang and every end has exactly 3 covering bins, so `phr + far = 50,000` for all 381 ends (`r2_overhang_by_end.tsv`, `r2_overhang_summary.tsv`). The round-1 `03_side_shares.py` already classified positions using the actual window bounds, so its **weight shares and rho values stand** (e.g. 73.794% / 37.661% PHR-side weight all arms; 87.41% / 72.78% clean arms); only the prose "25 kb each side" was wrong.

3. **HG002 margin-3 contrast numbers confirmed.** Under the HiC-Pro convention of round 1, HG002 margin ≥3 gives **882 finite-weight contacts on all arms, rho 0.3933** and **877 finite-weight contacts on clean arms, rho 0.1433**; nonzero-only rho is **0.1257 vs 0.1188** (all vs clean). We verified both from the matched-read matrices. Under the places convention the corresponding values are 884 finite-weight contacts on all arms, rho 0.3941 (nonzero-only 0.1306); 879 on clean arms, rho 0.1455 (nonzero-only 0.1237). The all-arm vs clean-arm difference is not evidence for a strong physical association: nearly identical retained contact counts give radically different full-matrix rho because excluded arms contribute predominantly empty cells and high-similarity pairs.

4. **HiC-Pro vs re-aligned places convention.** Round-2 uses **places** throughout. The two conventions differ only by a small re-alignment/position change at the 100-kb boundary: §3.5 lists every crossing read and shows the 882→884 count and 0.143344→0.145532 rho shift for HG002 clean margin 3. The HiC-Pro convention remains useful only for reconciling prior tables, and is included in `r2_boundary_convention_compare.tsv`.

5. **Simulation-overlap rule retracted.** We do **not** assert a rule that simulation overlap identifies artifact and exceeding simulation identifies genuine contact. The correct statements are: the overlapping-bin association can be generated by misplaced reads; the present cis-only simulation underpredicts clean-flank contacts; count-matched overlap does not validate that simulation; and placement accuracy, physical ligation and preferential proximity are distinct. Round-2 results are descriptive; they do not turn an excess over a simulation into proof of genuine contact.

---

## 2. Definitions, universe and outputs

- **Universe.** For each genome, arms present in `data_fb/{G}.windows.tsv` and the final33 distance matrix; `clean` drops `excluded_100pct=1` arms (table above); eligible arm pairs are unordered pairs on different chromosomes (486 / 517 / 517 / 456 / 517 / 517 pairs; 3,010 rows per window).
- **Windows.** Distances from the PHR edge (`distance_a`, `distance_b` in places): `0–100 kb`, `100–600 kb`, `600–1000 kb`; both mates must lie in the same window (exact-window logic). Contacts with mates in different windows are not assigned to any window.
- **Contacts.** Places rows between different chromosomes: already restricted to own edits ≤10, non-overlapping mates, copies removed, and different-chromosome contacts. `same_direction` is the pipeline telomere-direction flag `(strand=="+") == end.endswith("p")` equality between mates; `mapq` is the minimum re-aligned MAPQ; `margin` is `min(other_a, other_b)` = extra edits on the best other chromosome (9 = none with ≤8 extra edits). Similarity is `1 − D` from `data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv`; `sim_class` uses global positive inter-chromosomal quantiles q2 = 0.01209, q3 = 0.07131 (same coding as `fb_pois.py`).
- **Matrix normalisation.** Weighted matrix = sum over contacts of `w1·w2/(len_a+len_b)` with 50-kb balance weights from `data_fb/{G}_50000_bins.tsv.gz`, divided by the number of ordered haplotype-end pairs of each arm pair (exact `fb_m6b.py`/`06_six_genomes.py` normalisation). All six genomes have flank length exactly 100,000 bp per end. Raw-count matrix = raw contact counts per arm pair (same rows as `fb_pois.py`); both are reported.
- **Exposures.** In `r2_armpair_rows.tsv`: `n_ends_a/b` = number of 100-kb flank ends of each arm in that genome (CHM13 one per arm; HG002 2 ends for 36 arms + 1 each for 5 single-copy arms; others in `r2_arm_exposure.tsv`), `end_pair_exposure = n_ends_a·n_ends_b` (the `fb_pois.py` exposure offset), and `placed_ends_a/b` = number of placed mate ends observed on that arm in the window across all inter-chromosomal contacts. `r2_arm_exposure.tsv` lists all arms including excluded ones.
- **Zeros.** `zero_all` / `zero_m3` flags in the row table; occupancy and zero-pair counts in `r2_stratum_summary.tsv`; full margin × MAPQ × direction cell counts in `r2_dir_mapq_margin_cells.tsv`.
- **Reproduction checks** (`tables/r2_validation.tsv`, 19/19 passed): row-table counts sum correctly and reproduce the summary weighted rho to 4.8e-11; the clean margin 1/2/3/9 rows reproduce all 64 corresponding rows of `flank_bridge/tables/m6b.tsv` within 4.97e-5 (m6b's printed precision); HiC-Pro boundary reconciliation matches round-1 `series_bridge.tsv` exactly (0 difference, 20 rows); Lane C's unfiltered HiC-Pro clean-arm values reproduce to 4.7e-7; overhang arithmetic, MAPQ/arm agreement and arm-set membership checks pass.

**Output files:** `tables/r2_armpair_rows.tsv`; `tables/r2_arm_exposure.tsv`; `tables/r2_overhang_by_end.tsv`; `tables/r2_overhang_summary.tsv`; `tables/r2_stratum_summary.tsv`; `tables/r2_dir_mapq_margin_cells.tsv`; `tables/r2_m6b_verify.tsv`; `tables/r2_armset_sensitivity.tsv`; `tables/r2_armset_membership.tsv`; `tables/r2_boundary_summary.tsv`; `tables/r2_boundary_convention_compare.tsv`; `tables/r2_boundary_reconcile_reads.tsv`; `tables/r2_cleanarm_convention_verify.tsv`; `tables/r2_validation.tsv`.

---

## 3. Where the residual resides

### 3.1 Clean-arm association by distance window and contact-quality stratum

Values below are the six-genome **mean of per-genome weighted Mantel rho** (`rho_weighted_full`, zeros included; in parentheses `rho_weighted_nonzero`) from `tables/r2_stratum_summary.tsv`; `sum` is the rho of the contact matrices summed over the six genomes on the union arm-pair universe; `N` is unweighted places contacts summed over six; `occ` is the mean over six genomes of the per-genome fraction of eligible arm pairs with a nonzero weighted cell (the pooling over 3,010 rows is nearly identical; zero-pair counts quoted in the text use the pooled sums); `RR` is the mean exposure-adjusted top-class/low-class raw-count rate ratio.

| stratum | window | N | occ | mean rhoW (nonzero) | sum rhoW | RR top/low | genomes rho>0 |
|---|---|---:|---:|---|---:|---:|---:|
| all | 0–100 kb | 12,571 | 0.772 | 0.184 (0.180) | 0.215 | 1.98 | 6/6 |
| all | 100–600 kb | 136,645 | 0.986 | 0.210 (0.209) | 0.214 | 1.81 | 6/6 |
| all | 600–1000 kb | 52,520 | 0.955 | 0.123 (0.134) | 0.117 | 1.55 | 6/6 |
| margin ≥3 | 0–100 kb | 10,057 | 0.725 | 0.176 (0.160) | 0.195 | 1.62 | 6/6 |
| margin ≥3 | 100–600 kb | 127,305 | 0.979 | 0.199 (0.196) | 0.196 | 1.82 | 6/6 |
| margin ≥3 | 600–1000 kb | 49,746 | 0.942 | 0.117 (0.129) | 0.112 | 1.55 | 6/6 |
| margin ≥3, MAPQ=0 | 0–100 kb | 2,748 | 0.409 | 0.136 (0.173) | 0.221 | 1.69 | 5/6 |
| margin ≥3, MAPQ=0 | 100–600 kb | 37,246 | 0.801 | 0.203 (0.223) | 0.235 | 2.27 | 6/6 |
| margin ≥3, MAPQ=0 | 600–1000 kb | 14,819 | 0.705 | 0.108 (0.076) | 0.126 | 1.78 | 6/6 |
| margin ≥3, MAPQ≥1 | 0–100 kb | 7,309 | 0.668 | 0.158 (0.120) | 0.179 | 1.57 | 6/6 |
| margin ≥3, MAPQ≥1 | 100–600 kb | 90,059 | 0.973 | 0.188 (0.189) | 0.182 | 1.77 | 6/6 |
| margin ≥3, MAPQ≥1 | 600–1000 kb | 34,927 | 0.920 | 0.121 (0.138) | 0.108 | 1.55 | 6/6 |
| margin ≥3, MAPQ≥2 | 0–100 kb | 471 | 0.113 | 0.076 (−0.094) | 0.126 | 2.02 | 6/6 |
| margin ≥3, MAPQ≥2 | 100–600 kb | 5,939 | 0.559 | 0.128 (0.081) | 0.148 | 1.76 | 6/6 |
| margin ≥3, MAPQ≥2 | 600–1000 kb | 2,693 | 0.383 | 0.041 (0.030) | 0.015 | 1.45 | 4/6 |
| margin ≥3, same direction | 0–100 kb | 4,983 | 0.567 | 0.124 (0.136) | 0.156 | 1.49 | 5/6 |
| margin ≥3, same direction | 100–600 kb | 63,758 | 0.948 | 0.202 (0.198) | 0.200 | 1.85 | 6/6 |
| margin ≥3, same direction | 600–1000 kb | 24,911 | 0.869 | 0.130 (0.138) | 0.135 | 1.61 | 6/6 |
| margin ≥3, opposite direction | 0–100 kb | 5,074 | 0.582 | 0.176 (0.120) | 0.225 | 1.81 | 6/6 |
| margin ≥3, opposite direction | 100–600 kb | 63,547 | 0.950 | 0.190 (0.192) | 0.186 | 1.79 | 6/6 |
| margin ≥3, opposite direction | 600–1000 kb | 24,835 | 0.864 | 0.099 (0.130) | 0.091 | 1.50 | 6/6 |
| margin ≥3, MAPQ≥1, same dir | 0–100 kb | 3,637 | 0.500 | 0.098 (0.106) | 0.123 | 1.42 | 5/6 |
| margin ≥3, MAPQ≥1, same dir | 100–600 kb | 45,149 | 0.935 | 0.188 (0.187) | 0.187 | 1.80 | 6/6 |
| margin ≥3, MAPQ≥1, same dir | 600–1000 kb | 17,486 | 0.826 | 0.125 (0.156) | 0.130 | 1.61 | 6/6 |
| margin ≥3, MAPQ≥1, opposite dir | 0–100 kb | 3,672 | 0.511 | 0.164 (0.103) | 0.229 | 1.80 | 6/6 |
| margin ≥3, MAPQ≥1, opposite dir | 100–600 kb | 44,910 | 0.933 | 0.179 (0.185) | 0.172 | 1.75 | 6/6 |
| margin ≥3, MAPQ≥1, opposite dir | 600–1000 kb | 17,441 | 0.831 | 0.105 (0.138) | 0.085 | 1.50 | 6/6 |

**Window contrasts (weighted full rho, six genomes):**
- 0–100 kb > 100–600 kb: all 2/6; margin ≥3 2/6; MAPQ=0 0/6; MAPQ≥1 1/6; same direction 1/6; MAPQ≥1 same direction 1/6.
- 100–600 kb > 600–1000 kb: all 6/6; margin ≥3 6/6; MAPQ=0 6/6; MAPQ≥1 6/6; same direction 6/6; MAPQ≥1 same direction 6/6.
- 0–100 kb > 600–1000 kb: all 6/6; margin ≥3 6/6; same direction 2/6; MAPQ≥1 same direction 2/6.

Per-genome margin ≥3 rho (0–100 / 100–600 / 600–1000 kb): CHM13 0.110 / 0.190 / 0.066; HG002 0.146 / 0.157 / 0.095; HG00658 0.197 / 0.190 / 0.094; NA19036 0.150 / 0.201 / 0.145; HG02148 0.192 / 0.243 / 0.183; HG02559 0.263 / 0.212 / 0.120. All six genomes are positive in all three windows. For the well-placed same-direction cell (`margin ≥3, MAPQ ≥1, same dir`), per-genome rho at 0–100 kb is CHM13 −0.040, HG002 0.013, HG00658 0.118, NA19036 0.132, HG02148 0.142, HG02559 0.226; at 100–600 kb 0.188, 0.141, 0.174, 0.199, 0.226, 0.200; at 600–1000 kb 0.096, 0.073, 0.129, 0.132, 0.199, 0.120.

**Reading.** The residual is not concentrated in the nearest window. It is weakest at 600–1000 kb (still positive in all six genomes overall and at margin ≥3), intermediate at 0–100 kb, and strongest at 100–600 kb. The 0–100 kb window also has a substantially higher zero-arm-pair fraction (819/3,010 = 27.2% of genome × pair rows zero at margin ≥3 vs 63/3,010 = 2.1% at 100–600 kb and 174/3,010 = 5.8% at 600–1000 kb), but nonzero-only rho shows the same ordering (0.160 / 0.196 / 0.129), so the lack of a near-window excess is not an artefact of zero-inflation. Contact composition at 0–100 kb differs modestly in direction (CHM13 43.4% same-direction vs ~48–51% in other genomes/windows) and especially in MAPQ=0 share (CHM13 9.6% vs 1.6–2.2% farther in; HG002 ~46–47% in every window).

### 3.2 The HG002 MAPQ ≥1 discrepancy

B's apparently conflicting numbers are three different universes, not an arithmetic error:
- B's `exact_window` universe (1,435 finite-weight clean exact pairs, no edit/overlap/margin filter, HiC-Pro) retains **737** MAPQ≥1 contacts with rho **0.0558**.
- B's base-filtered universe (edits ≤10, no overlap, no copy, still without requiring a places row) retains **612** contacts with rho **0.0510**.
- The dialectician's margin-3 contrast is 877 finite-weight contacts: **478 MAPQ≥1** and **399 MAPQ=0**. Under places (adding the two boundary reads, both MAPQ 1), the same margin-3 split is **480 MAPQ≥1** and **399 MAPQ=0** (879 finite-weight contacts; unweighted 482 and 402). The MAPQ≥1 group carries rho **0.077** (nonzero-only 0.019), the MAPQ=0 group rho **0.189** (nonzero-only 0.201), and the combined margin-3 rho is 0.146. The two added boundary reads are both in the MAPQ≥1, same-direction group and raise the combined and MAPQ≥1 rho slightly relative to the HiC-Pro series but do not change the conclusion: **in HG002 at 0–100 kb, the margin-3 similarity association is carried more by MAPQ=0 contacts than by MAPQ≥1 contacts.**

The MAPQ=0 group is not a "no-placement" or low-chromosome-margin group: of the 402 HG002 MAPQ=0 margin-3 contacts (399 finite-weight), 332 are margin 9 and 70 are margin 3–8. MAPQ=0 therefore reflects ambiguity not represented by the best-other-chromosome extra-edit margin (e.g. homologous/repeat ambiguity within a chromosome or haplotype), not ambiguity between chromosomes. This is genome-specific: at 0–100 kb margin ≥3 the places rho for MAPQ=0 vs MAPQ≥1 is CHM13 −0.015 (3 contacts) vs 0.112; HG00658 0.177 vs 0.179; NA19036 0.131 vs 0.142; HG02148 0.114 vs 0.191; HG02559 0.223 vs 0.248; six-genome mean 0.136 vs 0.158, and other-five-genome mean 0.126 vs 0.174. HG002 is the only large-genome case where the MAPQ=0 subset exceeds the MAPQ≥1 subset at the near window (and at 100–600 kb, HG002 is 0.193 vs 0.136; at 600–1000 kb 0.087 vs 0.114).

### 3.3 Direction and arm type

Among clean arms, `same_direction` is ~50% of contacts in every arm-type class (pp/pq/qq) and every window (49–51%, except CHM13 0–100 kb at 43.4%), so the direction contrast is not a simple arm-type composition artefact. Direction is nevertheless only a relative telomere-orientation flag: for contacts inside the 0–100 kb flank (not at the telomere itself) it is a descriptive orientation, and both directions are reported. At 0–100 kb margin ≥3, same-direction contacts have lower mean rho than opposite-direction contacts (0.124 vs 0.176; 5/6 vs 6/6 genomes positive), while at 100–600 kb same/opposite are 0.202/0.190 and at 600–1000 kb 0.130/0.099. If `same_direction=1` is taken as the ligation-like direction (the mouse-analysis convention), there is **no near-specific excess** in ligation-compatible contacts: the same-direction margin≥3 rho rises from 0.124 at 0–100 kb to 0.202 at 100–600 kb and 0.130 at 600–1000 kb; with MAPQ≥1 it is 0.098 / 0.188 / 0.125.

### 3.4 Xq and partial-overlap sensitivity

`tables/r2_armset_sensitivity.tsv` (places convention, clean-arm deltas vs `clean`):

| armset | mean six rho, 0–100 kb all | delta | mean six rho, 0–100 kb margin≥3 | delta | mean six rho, 100–600 kb all | delta |
|---|---:|---:|---:|---:|---:|---:|
| all arms present | 0.3377 | +0.1539 | 0.3458 | +0.1696 | 0.3700 | +0.1597 |
| clean | 0.1838 | 0 | 0.1762 | 0 | 0.2103 | 0 |
| clean without Xq/Yq | 0.1524 | −0.0314 | 0.1494 | −0.0268 | 0.1896 | −0.0207 |
| clean without chr5_q | 0.1898 | +0.0061 | 0.1804 | +0.0042 | 0.2087 | −0.0016 |
| clean without any partial-overlap arm | 0.1919 | +0.0082 | 0.1819 | +0.0057 | 0.2110 | +0.0007 |
| clean without Xq/Yq and partial | 0.1632 | −0.0205 | 0.1575 | −0.0187 | 0.1910 | −0.0193 |

For CHM13/HG002 at 0–100 kb: clean 0.1005/0.1328 (all) and 0.1102/0.1455 (margin ≥3); no-5q 0.1048/0.1550 and 0.1126/0.1637; no-Xq 0.0780/0.1209 and 0.0885/0.1346. Partial-overlap arms therefore do not explain the residual (removing 5q slightly increases it); dropping Xq lowers the near-window association more than mid/far, and the no-Xq/no-partial cell remains positive in every genome at 100–600 kb (mean 0.191). At 600–1000 kb the clean armsets are nearly unchanged by Xq/partial removal (mean 0.120–0.128).

### 3.5 HiC-Pro versus re-aligned boundary contacts, by read ID

`pairs_flank_{G}.v3.tsv.gz` contains 27,344 (CHM13) / 51,318 (HG002) inter-chromosomal pairs; 19,450 / 41,341 are absent from the places table (read-level preprocessing), leaving **7,894 / 9,977 matched reads**. Among matched reads there are **0 arm mismatches and 0 MAPQ mismatches**; MAPQ in places equals the HiC-Pro minimum MAPQ for every matched read.

Boundary crossings between the HiC-Pro 5' position and the re-aligned midpoint distance are **8 reads total** (`tables/r2_boundary_reconcile_reads.tsv`; all happen to be top similarity class):

| genome | read | arm pair | clean | margin | dir | MAPQ | HiC dist a/b | places dist a/b | category |
|---|---|---|---|---:|---:|---:|---|---|---|
| CHM13 | E00527:184:H2LF7CCX2:2:2103:31629:37155 | chr15_p–chr22_p | no | 0 | 0 | 1 | 100,015 / 9,217 | 9,289 / 99,940 | places in, HiC out |
| CHM13 | E00527:184:H2LF7CCX2:2:2222:6938:22335 | chr15_p–chr22_p | no | 0 | 0 | 1 | 99,942 / 84,214 | 100,016 / 84,164 | HiC in, places out |
| HG002 | A00675:47:HHVLFDRXX:1:2172:13783:14497 | chrY_p–chrX_p | no | 0 | 0 | 1 | 99,938 / 49,622 | 49,525 / 100,062 | HiC in, places out |
| HG002 | A00675:47:HHVLFDRXX:1:2213:20066:17237 | chr13_p–chr14_p | no | 0 | 0 | 1 | 99,296 / 100,078 | 99,408 / 99,953 | places in, HiC out |
| HG002 | A00675:47:HHVLFDRXX:1:2235:12255:12727 | chr15_p–chr14_p | no | 0 | 0 | 1 | 56,458 / 100,062 | 99,966 / 56,541 | places in, HiC out |
| HG002 | A00675:47:HHVLFDRXX:1:2256:32488:25848 | chr15_p–chr13_p | no | 0 | 0 | 1 | 69,598 / 100,001 | 69,722 / 99,903 | places in, HiC out |
| HG002 | A00675:47:HHVLFDRXX:2:2114:8332:26256 | chr16_q–chr9_q | **yes** | 9 | 1 | 1 | 23,462 / 100,119 | 23,380 / 99,995 | places in, HiC out |
| HG002 | A00675:47:HHVLFDRXX:2:2130:1606:30702 | chr22_q–chr19_q | **yes** | 9 | 1 | 1 | 100,027 / 99,948 | 99,955 / 99,867 | places in, HiC out |

(Exact coordinates, distances, edits, weights, similarity and deltas are in `r2_boundary_reconcile_reads.tsv`; the two clean reads are the only boundary crossings that affect the clean-arm statistics. Their re-aligned midpoints move one mate 72–124 bp inside the 100-kb boundary; both are margin 9, MAPQ 1, same direction and top similarity: `chr16_q–chr9_q` similarity 0.4260, `chr22_q–chr19_q` 0.8027.)

`tables/r2_boundary_convention_compare.tsv` gives the matched-read counts and rho under both conventions (HiC-Pro recomputation matches `series_bridge.tsv` exactly, difference 0):

| genome / armset | margin | pairs HiC → places | weighted contacts HiC → places | rho HiC → places | delta rho |
|---|---:|---|---|---|---:|
| CHM13 clean | 0 | 447 → 447 | 423 → 423 | 0.100411 → 0.100474 | +0.000063 |
| CHM13 clean | 3 | 247 → 247 | 225 → 225 | 0.110136 → 0.110201 | +0.000065 |
| HG002 clean | 0 | 1,062 → 1,064 | 1,056 → 1,058 | 0.130257 → 0.132799 | +0.002541 |
| HG002 clean | 1 | 945 → 947 | 940 → 942 | 0.135533 → 0.137860 | +0.002326 |
| HG002 clean | 2 | 908 → 910 | 903 → 905 | 0.142044 → 0.144257 | +0.002213 |
| HG002 clean | 3 | 882 → 884 | 877 → 879 | 0.143344 → 0.145532 | +0.002187 |
| HG002 clean | 9 | 753 → 755 | 749 → 751 | 0.114806 → 0.117846 | +0.003040 |
| HG002 all | 0 | 3,877 → 3,881 | 3,866 → 3,870 | 0.325518 → 0.326737 | +0.001219 |
| HG002 all | 3 | 887 → 889 | 882 → 884 | 0.393267 → 0.394057 | +0.000791 |

For CHM13 all arms margin 0 the net crossing cancels (1 in and 1 out, both excluded arms; 1,851 → 1,851 contacts, rho +3.7e-5); at margin 3 CHM13 all arms is unchanged (253 → 253, rho +3.9e-5 from weight-only differences) and clean CHM13 is unchanged. The large differences between the HiC-Pro `ex_all` counts (e.g. 1,442 HG002 clean pairs) and places counts (1,064) are **not** boundary effects: they are the read-level filters inherited from the places/reads tables (edits ≤10, no overlap, no copies and readable places), as documented in the round-1 series. Under the unfiltered HiC-Pro exact-window convention, `r2_cleanarm_convention_verify.tsv` reproduces Lane C's clean-arm values exactly (CHM13 0.100546, HG002 0.159855; clean no-5q 0.100009 / 0.188608). Round-2 tables use the places convention throughout.

---

## 4. Response to the dialectician's localization test

The stated decision rule is: *a near-specific excess among well-placed ligation-compatible contacts favors localization; distance-invariant or ambiguity-specific effects favor alternatives.* The round-2 numbers do **not** show a near-specific excess:

1. **No distance peak at 0–100 kb.** Mean six weighted rho (clean, margin ≥3) is 0.176 / 0.199 / 0.117 across 0–100 / 100–600 / 600–1000 kb; 0–100 exceeds 100–600 in only 2/6 genomes, while 100–600 exceeds 600–1000 in 6/6. The same ordering holds for nonzero-only rho (0.160 / 0.196 / 0.129), summed-contact matrices (0.195 / 0.196 / 0.112), raw-count rho (0.195 / 0.208 / 0.130), and the exposure-adjusted top/low class rate ratio (1.62 / 1.82 / 1.55). The opposite-direction margin-≥3 subset is nominally higher at 0–100 kb in 4/6 genomes, but its six-genome mean is still lower at 0–100 kb (0.176 vs 0.190).
2. **Well-placed ligation-compatible contacts are not enriched near the PHR.** Restricting to margin ≥3, MAPQ ≥1 and same telomere direction gives mean rho 0.098 / 0.188 / 0.125; the strict MAPQ ≥2 + margin ≥3 + same-direction cell gives 0.049 / 0.119 / 0.059. If the opposite telomere direction is considered, the near-window value is higher (0.164 at MAPQ ≥1 margin ≥3) but is still below its 100–600 kb value (0.179) and is not near-specific.
3. **The one clear ambiguity-specific pattern is genome-specific.** In HG002 at 0–100 kb margin ≥3, MAPQ=0 contacts carry rho 0.189 while MAPQ≥1 contacts carry 0.077; the added places boundary reads are both MAPQ 1 and only move the combined value from 0.1433 to 0.1455. In the other five genomes MAPQ=0 is not systematically higher (0–100 kb mean 0.126 vs 0.174 for MAPQ=0 vs MAPQ≥1; all-six 0.136 vs 0.158). Thus the near residual is not purely ambiguity-driven, but a large part of the HG002 near residual is.
4. **Partial overlap and Xq do not rescue a near-specific signal.** Removing chr5_q/partial-overlap arms slightly raises the 0–100 kb rho (it does not remove it); removing Xq lowers the 0–100 kb rho more than 100–600/600–1000, and the residual remains positive in every genome at 100–600 kb.

The descriptive pattern therefore favors the **alternative** class in the dialectician's rule (distance-invariant / broad organization or shared measurement/misplacement structure) over PHR-local physical proximity. Consistent with the round-1 cautions, this is not a claim that the original overlapping-bin correlation was entirely artifact, nor that the residual has been shown to be artificial. The overlapping-bin association can be generated by misplaced reads; the present cis-only simulation underpredicts clean-flank contacts; and placement accuracy, physical ligation and preferential proximity remain distinct.

---

## 5. Reproduction and files

- Scripts: `scripts/r2_lib.py`, `r2_01_arm_pair_rows.py`, `r2_02_stratum_summary.py`, `r2_03_armset_sensitivity.py`, `r2_04_boundary_reconcile.py`, `r2_05_validate.py`; logs `r2_logs_01.txt` … `r2_logs_05.txt`; commands appended to `commands.log`.
- Tables (`tables/`): `r2_armpair_rows.tsv` (9,030 rows; 44 columns), `r2_arm_exposure.tsv` (224 genome-arm rows), `r2_overhang_by_end.tsv` (381 ends), `r2_overhang_summary.tsv`, `r2_stratum_summary.tsv` (1,242 rows = 23 strata × 2 armsets × 3 windows × (6 genomes + 3 aggregates)), `r2_dir_mapq_margin_cells.tsv` (1,028 non-empty cells), `r2_m6b_verify.tsv` (64 rows, max |Δ| 4.97e-5), `r2_armset_sensitivity.tsv` (1,008 rows), `r2_armset_membership.tsv`, `r2_boundary_summary.tsv`, `r2_boundary_convention_compare.tsv` (20 rows), `r2_boundary_reconcile_reads.tsv` (8 reads), `r2_cleanarm_convention_verify.tsv`, `r2_validation.tsv` (19/19 checks passed).
- No files outside `reconciliation/lanes/A/` were edited; no git commands were run.

---

**What this establishes**

1. **Eligible arm-pair rows and exposures are complete for the three windows and six genomes.** The clean-arm universe is 3,010 genome × arm-pair rows per window (486/517/517/456/517/517 by genome), with counts by direction, MAPQ, margin, exposure and zero flags; the row table reproduces the weighted Mantel rho to <1e-9 and the clean margin 1/2/3/9 rows reproduce `m6b.tsv` at its printed precision.
2. **There is no near-specific excess at 0–100 kb overall.** For all contacts, margin ≥3, same-direction contacts and the well-placed same-direction subsets, the 0–100 kb association is not higher than 100–600 kb (0–2/6 genomes), and 100–600 kb is higher than 600–1000 kb in 5–6/6. The six-genome mean weighted rho is 0.176 / 0.199 / 0.117 (margin ≥3) and the summed-contact rho is 0.195 / 0.196 / 0.112; exposure-adjusted top/low rate ratios are 1.62 / 1.82 / 1.55. Only the opposite-direction margin-≥3 subset is nominally higher at 0–100 kb in 4/6 genomes, and its mean is still lower (0.176 vs 0.190).
3. **Well-placed ligation-compatible contacts do not show a near excess.** The same-direction + margin ≥3 + MAPQ ≥1 subset has mean rho 0.098 / 0.188 / 0.125; the stricter MAPQ ≥2 same-direction subset has 0.049 / 0.119 / 0.059. At 0–100 kb the opposite-direction subset is higher (0.164 vs 0.098 with MAPQ ≥1), and at 0–100 kb same-direction is lower than opposite-direction (0.124 vs 0.176 at margin ≥3).
4. **The HG002 MAPQ ≥1 discrepancy is resolved and is genome-specific.** B's 737 → 612 → 480 counts are successive exact-read universes; on the 877/879 margin-3 contacts, MAPQ=0 carries rho 0.189 vs 0.077 for MAPQ≥1, with 82.6% of MAPQ=0 contacts at margin 9 (ambiguity not captured by chromosome-level edit margin). No other genome shows this MAPQ=0 excess (other-five-genome 0–100 kb mean 0.126 vs 0.174 for MAPQ=0 vs MAPQ≥1; all six 0.136 vs 0.158).
5. **Boundary differences are fully accounted for by 8 reads.** Clean-arm changes are confined to two HG002 top-similarity reads; they explain 882→884 contacts and 0.143344→0.145532 (clean margin 3). HiC-Pro computations match round 1 exactly, unfiltered clean-arm values match Lane C to 4.7e-7, and all other round-2 numbers use the places convention.
6. **Xq and partial-overlap sensitivity is bounded.** Removing chr5_q or all partial-overlap arms slightly increases the 0–100 kb rho; removing Xq/Yq lowers it by 0.031 mean (0.027 at margin ≥3) without eliminating the 100–600 kb residual (0.191); the residual is not driven by the 15% chr5_q overlap or the 1% chr19_q overlap.
7. **Round-1 prose corrections are verified.** The clean definition is fixed (100%-PHR arms excluded; Xq retained); the overhang is 0–50 kb per side depending on edge modulo 50 kb (example chr11_p 36,736 bp); the HG002 margin-3 contrast is confirmed; the HiC-Pro/places convention is fixed; the simulation-overlap inference rule is withdrawn.

**What remains uncertain**

1. **Genuine proximity versus misplacement remains unresolved.** The cross-window pattern favors distance-invariant/broad or ambiguity-specific alternatives over PHR localization, but it does not identify how much of the residual is biological. A calibrated **similarity-neutral trans-background** model (C's next-round order) is still required to compare held-out counts, occupancy, orientation, retention and similarity contrasts simultaneously.
2. **The window ordering is not a simple decay.** 100–600 kb is stronger than both 0–100 kb and 600–1000 kb in most genomes and strata. This could reflect arm-pair exposure/composition, read-density variation, mapping structure, or genuine broader chromosome-end organization; the Mantel rho across all arm pairs is not additive, and no exposure-adjusted arm-effect model was fitted here (D's next-round order).
3. **The association at 0–100 kb is weak and heterogeneously supported.** Mean margin ≥3 rho is 0.176 across six genomes (range 0.110–0.263), nonzero-only 0.160; MAPQ ≥2 + margin ≥3 retains 471 contacts across six (CHM13 contributes 242 unweighted/220 weighted; HG002 19), and the strict same-direction cell only 222 contacts. Point estimates lack new permutation/bootstrap intervals in this round; cross-genome signs are consistent overall but individual genome differences are wide.
4. **The direction field's biological interpretation is limited.** `same_direction` is a telomere-relative orientation flag; for internal flank contacts it is not a direct assay of ligation compatibility. Both directions were reported, but a definitive ligation-compatible subset would require read-level cut-site/orientation evidence like the mouse analysis.
5. **MAPQ=0 is not fully explained.** In HG002, MAPQ=0 margin-3 contacts are mostly margin 9, suggesting within-chromosome/homolog or repetitive-sequence ambiguity rather than between-chromosome ambiguity, but the exact alternative placements are not resolved by the places table alone; MAPQ≥2 is too sparse outside CHM13 for a balanced six-genome comparison.
6. **Boundary reconciliation is limited to the 0–100 kb/100–150 kb boundary and CHM13/HG002.** `pairs_flank` only contains flank-bin pairs, so there is no HiC-Pro comparison at 600–1000 kb; the six-genome comparison relies on places re-alignment alone. The two clean HG002 boundary reads change rho by 0.0022; any manuscript number must state the single convention chosen.
7. **The partial-overlap/Xq sensitivity does not replace a full arm-effect/covariate analysis.** Removing Xq or partial arms changes the near-window rho by up to 0.03; whether this reflects sex-chromosome biology, mappability or arm composition needs the joint model with arm effects, covariates and exposure (D).
