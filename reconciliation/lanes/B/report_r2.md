> **Note (2026-12-31, operator ruling L15/L16).** This verdict was written using the per-arm-effect model as the conditional control. The operator ruled the per-arm effect not a valid control (conditioning on an arm's total contact is conditioning on the outcome under the hypothesis). Marginal (no per-arm effect) estimates are primary: six-genome flank 1.551 / 1.740 (0–100 / 100–600 kb) and four-map PHR 3.110/2.746/2.210 … 2.226/1.479/1.001. Revised verdict: association established, attribution/localization open. See REPORT.md and LEDGER L15–L16.

# Lane B — round 2: MAPQ ≥ 1 selection and matched-loss thinning of the PHR selection change

**Scope.** Round 1 of Lane B (`report.md`) reconstructed the 50 kb Hi-C flank contact universe
(CHM13, HG002) and compared every filter with random thinning. Round 2 carries out the
dialectician's order in `reconciliation/briefs/lane_B_r2.md`: (i) test whether the MAPQ ≥ 1
selection is exceptional, including its complement, the four joint MAPQ/margin strata and
whole-molecule thinning of the PHR selection change; (ii) correctly attribute occupancy versus
positive-cell correlation; (iii) repeat the main PHR selection change (UNIQUE = 0 → 1 → 3 on the
four certain-contact maps) by thinning whole molecules within assay. Everything written here is
under `reconciliation/lanes/B/` (`r2_*` tables and scripts); no `submission/` or `response/`
file was edited and no git command was run.

**Bottom line.**
- **MAPQ ≥ 1 is exceptional in HG002 clean arms, but not in CHM13.** In HG002 clean exact
  windows, MAPQ ≥ 1 retains 737/1,435 contacts and gives Mantel rho **0.0558**, against a
  count-matched whole-contact thinning mean of **0.1442 ± 0.0239** (5,000 draws; **5,000/5,000 at or
  above actual**, i.e. frac_null_ge_actual = 1.000 and none at or below, z = **−3.69**). On the readable/edits ≤ 10/no-overlap/no-copy base it retains
  612 with rho **0.0510** against **0.1266 ± 0.0247** (z = **−3.06**). The **complement
  (MAPQ = 0)** carries the association: 698 contacts, rho **0.2168** vs thinning **0.1431 ±
  0.0253** (z = **+2.92**, 0.14% draws at or above actual). Occupancy is essentially unchanged
  (MAPQ ≥ 1: 309 non-empty arm pairs vs null mean 310.5; coverage 0.598 vs 0.601), so this is not
  an occupancy artifact. In CHM13 clean arms MAPQ ≥ 1 (430 contacts) gives **0.0983** vs
  **0.0966 ± 0.0135** (z = +0.13): no exception. All-arms results are in §1.5.
- **In HG002, MAPQ = 0 on clean exact arms is mostly not ambiguity between chromosomes.**
  Using the sequence-level places table (`other_a/other_b`, which collapses the maternal and
  paternal copies of a chromosome as one sequence): MAPQ 0 contacts have median margin **9**,
  **57.2%** have margin ≥ 3, **47.1%** have `other = 9` (no alternative within 8 extra edits) and
  only **9.0%** have `other = 0`. MAPQ 1 is nearly identical (median 9; 64.6% margin ≥ 3;
  56.7% `other = 9`; 7.5% `other = 0`). The HG002 allValidPairs MAPQ is near-binary (0: 698,
  1: 711, 2: 7, 11: 19; MAPQ ≥ 2 is only 26/1,435 = **1.81%**). By contrast CHM13 MAPQ 0 is
  chromosome-ambiguous: median margin **0**, only **5.1%** margin ≥ 3, **67.8%** `other = 0`,
  3.4% `other = 9`. The low HG002 MAPQ is therefore consistent with ambiguity on the same
  chromosome end (haplotype copies or repeats), not primarily with cross-chromosome misplacement.
- **The PHR selection-change attenuation is not explained by matched loss of real molecules.**
  The four-map UNIQUE = 0 → 1 → 3 ratios reproduce exactly: joint **2.9617 → 1.7584 → 1.6117**
  (all 15 level/threshold rows match committed `main.tsv`/`more.tsv`, including per-map values).
  Whole-molecule thinning of the real contacts within each assay at the retained counts gives
  null mean **1.596 ± 0.119** at UNIQUE = 1 (actual 1.758, **8.2%** of draws ≥ actual, z = +1.36)
  and **1.159 ± 0.307** at UNIQUE = 3 (actual 1.612, **9.0%** of draws ≥ actual, z = +1.47): the
  actual ratio is *above* the matched-loss mean, not attenuated beyond it. Weight-matched and
  monomer-pair-independent comparators agree (U1 1.650 ± 0.149 / 1.660 ± 0.145; U3 1.197 ± 0.438
  / 1.193 ± 0.500).
- **The attenuation comes from the simulated-exposure filter (T), not from removing similar
  observed contacts.** Holding all real contacts at UNIQUE = 0 and filtering only the simulated
  exposure gives **1.552** (T1) / **0.845** (T3) versus 2.962 at R0T0; holding the exposure at T0
  and filtering only real contacts gives **3.348** (R1) / **5.009** (R3). Similarity-class
  retention confirms the selective removal is in the exposure: pooled real top/low weight
  retention is **1.469** at U1 vs whole-molecule null **1.072 ± 0.043** (and 1.810 vs 1.171 ±
  0.104 at U3), whereas simulated-exposure top/low retention is **0.558** vs null **0.991 ±
  0.025** (0.728 vs 0.994 ± 0.048 at U3; actual below all 2,000 draws). C must determine whether
  the simulated contacts removed by the uniqueness rule are misplaced or genuine.

---

## 0. Corrections carried from the dialectician round 1

1. **HG002 clean-arm MAPQ ≥ 2 is 26/1,435 = 1.81%**, not approximately 1/16 (the Ledger L1
   wording). AllValidPairs MAPQ values on the 1,435 HG002 clean exact contacts are
   `{0: 698, 1: 711, 2: 7, 11: 19}`. This is now reported in
   `tables/r2_mapq0_diagnostics.tsv` and `tables/r2_mapq1_thinning.tsv`.
2. **Arm-pair-stratified thinning** (`tables/thinning_stratified.tsv`, round 1) fixes each arm
   pair's observed retained count, so it diagnoses within-arm-pair weighting/profile; it cannot
   show that retention itself is unbiased. In this round every judgement about selective removal
   is made with whole-molecule / whole-contact thinning from the pre-filter universe against
   named parent universes (`tables/r2_mapq1_thinning.tsv`), not with the stratified null.
3. **The 37.66% and 42.2% PHR-side shares are different quantities and both stand.** Lane A's
   position-level **balance-weight** share is 37.661% (HG002 all arms 50 kb;
   `lanes/A/tables/side_shares_check.tsv`). Lane B's **normalized matrix contribution** is
   3.85059 × 10⁻⁶ / 9.117 × 10⁻⁶ = **42.24%** (`tables/side_class_stats.tsv`, `any_phr_side`,
   HG002 all arms), because Lane B additionally divides by `size_i + size_j` and the number of
   haplotype-label combinations. They are not averaged or treated as one number.
4. **The calibrated flank placement probabilities are sensitivity calculations, not measured
   flank probabilities.** Round-1 `tables/weighted_contacts_flank.tsv`,
   `accuracy_retention_tradeoff_real.tsv` and `accuracy_retention_margin_tech.tsv` apply
   Hi-C/Pore-C/CiFi placement accuracy calibrated on PHR-planted contacts to flank contacts.
   They remain sensitivity analyses; no measured flank truth exists in these tables. No new
   calibrated flank probability is claimed here.

---

## 1. Flank MAPQ ≥ 1 thinning analysis

### 1.1 Protocol

`scripts/r2_01_flank_mapq1.py` uses the round-1 loader (`scripts/laneB_lib.py`, exact
reproduction of the published 50 kb series) on the exact-window inter-chromosomal arm-pair
universe, armsets 3 (clean arms; primary) and 0 (all arms; context). Each null draws
`n = actual retained contact count` whole read pairs without replacement from the named parent
pre-filter universe, keeps each contact's original `val` weight and the published normalisation,
and recomputes (i) the full-matrix Mantel rho over all arm pairs including zeros, (ii) rho over
positive cells only (`c > 0`), (iii) non-empty arm pairs / coverage. Seeds are
`20270101 + 1000·genome_index + 100·armset + 10·step_index + parent_index`; 5,000 draws on clean
arms and 2,000 on all arms; arm-resampling bootstrap intervals 500 / 200 draws (seed 20270102).
In all tables `frac_null_ge_actual` is the fraction of null draws at or above the actual value:
values near 1 mean the actual value lies below the null distribution, values near 0 mean it lies
above it (the complementary `frac_null_le_actual` is in `tables/r2_mapq1_thinning.tsv`).
Counts are unweighted contact counts (each retained read pair has its original weight); "same
counts and weights" therefore means n retained pairs with their original `val` weights. The
parent universes are `exact_all` (all exact-window pairs), `base` (exact × readable × edits ≤ 10
× no overlapping mates × no copies), `margin_ge3` (`exact & m_mg ≥ 3`), `margin_lt3_mdef`, and
`mdef` (`base` with a defined places-table margin ≥ 0).

### 1.2 Clean-arm MAPQ ≥ 1 and complements

Full table: `tables/r2_mapq1_thinning.tsv` (76 rows; columns include actual and null full rho,
nonzero rho, empty pairs, coverage, tails and z).

| genome | step (parent) | n | rho full | rho non-zero | non-empty / coverage | null rho mean ± sd | frac ≥ actual | z |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| CHM13 | exact_all | 489 | 0.1005 | 0.0647 | 187 / 0.385 | — | — | — |
| CHM13 | MAPQ ≥ 1 (exact) | 430 | 0.0983 | 0.0712 | 184 / 0.379 | 0.0966 ± 0.0135 | 0.453 | +0.13 |
| CHM13 | MAPQ = 0 (exact complement) | 59 | 0.0580 | 0.4196 | 12 / 0.025 | 0.0596 ± 0.0391 | 0.515 | −0.04 |
| CHM13 | MAPQ ≥ 1 on base (base) | 380 | 0.1018 | 0.0357 | 168 / 0.346 | 0.0962 ± 0.0125 | 0.326 | +0.45 |
| CHM13 | MAPQ = 0 on base (base) | 43 | 0.0479 | 0.6606 | 10 / 0.021 | 0.0577 ± 0.0415 | 0.597 | −0.24 |
| CHM13 | margin ≥ 3 (exact) | 225 | 0.1101 | −0.0130 | 149 / 0.307 | 0.0785 ± 0.0299 | 0.147 | +1.06 |
| CHM13 | margin ≥ 3 & MAPQ ≥ 1 (margin ≥ 3) | 222 | 0.1116 | −0.0152 | 147 / 0.302 | 0.1093 ± 0.0046 | 0.297 | +0.50 |
| CHM13 | margin ≥ 3 & MAPQ = 0 (margin ≥ 3) | 3 | −0.0147 | 0.5000 | 3 / 0.006 | 0.0129 ± 0.0458 | 0.721 | −0.60 |
| CHM13 | margin < 3 & MAPQ ≥ 1 (mdef<3) | 158 | −0.0217 | 0.1535 | 35 / 0.072 | −0.0033 ± 0.0172 | 0.858 | −1.07 |
| CHM13 | margin < 3 & MAPQ = 0 (mdef<3) | 40 | 0.0808 | 0.3810 | 8 / 0.016 | 0.0366 ± 0.0335 | 0.092 | +1.32 |
| HG002 | exact_all | 1435 | 0.1599 | 0.2025 | 395 / 0.764 | — | — | — |
| HG002 | **MAPQ ≥ 1 (exact)** | **737** | **0.0558** | **0.0959** | **309 / 0.598** | **0.1442 ± 0.0239** | **1.000** | **−3.69** |
| HG002 | **MAPQ = 0 (exact complement)** | **698** | **0.2168** | **0.1748** | **292 / 0.565** | **0.1431 ± 0.0253** | **0.0014** | **+2.92** |
| HG002 | **MAPQ ≥ 1 on base (base)** | **612** | **0.0510** | **0.0769** | **285 / 0.551** | **0.1266 ± 0.0247** | **0.9994** | **−3.06** |
| HG002 | MAPQ = 0 on base (base) | 531 | 0.1945 | 0.1454 | 259 / 0.501 | 0.1237 ± 0.0270 | 0.0038 | +2.62 |
| HG002 | margin ≥ 3 (exact) | 877 | 0.1433 | 0.1188 | 348 / 0.673 | 0.1479 ± 0.0208 | 0.580 | −0.22 |
| HG002 | **margin ≥ 3 & MAPQ ≥ 1 (margin ≥ 3)** | **478** | **0.0742** | **0.0080** | **265 / 0.513** | **0.1321 ± 0.0255** | **0.9884** | **−2.27** |
| HG002 | **margin ≥ 3 & MAPQ = 0 (margin ≥ 3)** | **399** | **0.1889** | **0.2009** | **236 / 0.456** | **0.1265 ± 0.0282** | **0.014** | **+2.21** |
| HG002 | margin < 3 & MAPQ ≥ 1 (mdef<3) | 83 | −0.0652 | −0.0266 | 37 / 0.072 | 0.0034 ± 0.0247 | 0.997 | −2.78 |
| HG002 | margin < 3 & MAPQ = 0 (mdef<3) | 96 | 0.0708 | 0.2437 | 51 / 0.099 | 0.0020 ± 0.0227 | 0.0008 | +3.03 |

Notes:
- In CHM13 the margin ≥ 3 split by MAPQ is degenerate: only 3 of 225 contacts have MAPQ = 0
  (222 have MAPQ ≥ 1), so `margin_ge3 & MAPQ ≥ 1` is almost its whole parent universe and its
  null (0.1093 ± 0.0046) is correspondingly narrow. The CHM13 margin ≥ 3 step itself has full
  rho 0.1101 vs 0.0785 ± 0.0299 (85th percentile), but its positive-cell rho is −0.0130 (null
  0.0838 ± 0.0700) and its coverage 0.307 vs null 0.228: as in round 1, the full-matrix value is
  carried by which pairs are non-empty, not by graded contact strength in occupied pairs.
- HG002 MAPQ ≥ 1 has an occupancy equal to random thinning (309 non-empty vs 517 − 206.5 =
  310.5; coverage 0.598 vs 0.601) while both its full rho (0.0558 vs 0.1442) and its
  positive-cell rho (0.0959 vs null 0.1527 ± 0.0387) are lower: the attenuation is retained
  association strength, not pair occupancy. Its complement MAPQ = 0 has *lower* occupancy than
  its null (292 vs 517 − 214.0 = 303.0; coverage 0.565 vs 0.586) yet higher rho (0.2168 vs
  0.1431) and positive-cell rho (0.1748 vs 0.1477 ± 0.0403), so the association concentrates in
  MAPQ = 0 occupied pairs.
- Within the 877 HG002 margin ≥ 3 contacts, the 478 with MAPQ ≥ 1 have a positive-cell rho of
  0.0080 (null within margin ≥ 3: 0.0949 ± 0.0443) and full rho 0.0742 (null 0.1321 ± 0.0255;
  frac_null_ge_actual 0.9884, i.e. 1.16% of draws at or below actual); the 399 with MAPQ = 0
  have positive-cell rho 0.2009 (null 0.0892 ± 0.0501; frac_null_ge_actual 0.014) and full rho
  0.1889 (null 0.1265 ± 0.0282). So the margin ≥ 3 association is carried by the MAPQ = 0
  complement.
- On the readable base (which includes 87 HG002 contacts with a missing places margin: 51
  MAPQ ≥ 1, 36 MAPQ = 0), the MAPQ ≥ 1 excess removal persists: 612 contacts rho 0.0510 vs
  parent-base null 0.1266 ± 0.0247 (frac_null_ge_actual 0.9994; 0.06% at or below actual; vs
  exact-window null 0.1397 ± 0.0273, frac_null_le_actual 0.0006).

### 1.3 The four joint MAPQ/margin strata (clean arms)

`tables/r2_joint_strata.tsv` reports the four strata on the margin-defined readable base
(423 CHM13, 1,056 HG002) and the additional missing-margin rows on the readable base.

| genome | stratum | n | total val | non-empty / coverage | rho full | rho non-zero |
|---|---|---:|---:|---:|---:|---:|
| CHM13 | MAPQ ≥ 1, margin ≥ 3 | 222 | 2.550 × 10⁻⁷ | 147 / 0.302 | 0.1116 | −0.0152 |
| CHM13 | MAPQ ≥ 1, margin 0–2 | 158 | 1.154 × 10⁻⁷ | 35 / 0.072 | −0.0217 | 0.1535 |
| CHM13 | MAPQ = 0, margin ≥ 3 | 3 | 3.130 × 10⁻⁹ | 3 / 0.006 | −0.0147 | 0.5000 |
| CHM13 | MAPQ = 0, margin 0–2 | 40 | 2.578 × 10⁻⁸ | 8 / 0.016 | 0.0808 | 0.3810 |
| HG002 | **MAPQ ≥ 1, margin ≥ 3** | **478** | 9.226 × 10⁻⁸ | 265 / 0.513 | **0.0742** | **0.0080** |
| HG002 | MAPQ ≥ 1, margin 0–2 | 83 | 1.215 × 10⁻⁸ | 37 / 0.072 | −0.0652 | −0.0266 |
| HG002 | **MAPQ = 0, margin ≥ 3** | **399** | 7.657 × 10⁻⁸ | 236 / 0.456 | **0.1889** | **0.2009** |
| HG002 | MAPQ = 0, margin 0–2 | 96 | 1.451 × 10⁻⁸ | 51 / 0.099 | 0.0708 | 0.2437 |

HG002 readable base missing margin (excluded from the four strata): 51 MAPQ ≥ 1, rho 0.0990,
non-zero 0.0749, 43 non-empty; 36 MAPQ = 0, rho 0.0042, non-zero 0.2378, 33 non-empty.
The table also gives the same strata on all arms (`armset = 0`): all-arms HG002 MAPQ ≥ 1 &
margin ≥ 3 gives rho 0.3117 (n = 482) and MAPQ = 0 & margin ≥ 3 gives 0.3511 (n = 400).
When the PHR-flank arms are included, MAPQ ≥ 1 is only modestly below its margin ≥ 3
within-all-arms null (0.3382 ± 0.0172; z = −1.54, frac_null_ge_actual 0.938) and MAPQ = 0 is
modestly above (0.3194 ± 0.0191; z = +1.66), far weaker than the clean-arm contrast (z = −2.27
and +2.21). This is the same all-arm/clean-arm contrast noted in round 1.

### 1.4 Is HG002 MAPQ 0 homolog ambiguity rather than between-chromosome ambiguity?

`tables/r2_mapq0_diagnostics.tsv` and `tables/r2_mapq0_margin_crosstab.tsv`:

| genome | MAPQ group (exact clean) | n | median margin (defined) | margin ≥ 3 | margin missing | other = 0 | other = 9 | median pl_mq | pl_mq ≥ 2 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CHM13 | 0 | 59 | 0 | 0.051 | 0.271 | **0.678** | 0.034 | 0 | 0 |
| CHM13 | 1 | 147 | 0 | 0.014 | 0.095 | **0.884** | 0.014 | 1 | 0 |
| CHM13 | ≥ 2 | 283 | 9 | 0.777 | 0.127 | 0.046 | 0.640 | 21 | 0.873 |
| HG002 | 0 | 698 | **9** | **0.572** | 0.291 | **0.090** | **0.471** | 0 | 0 |
| HG002 | 1 | 711 | **9** | **0.646** | 0.239 | **0.075** | **0.567** | 1 | 0 |
| HG002 | ≥ 2 | 26 | 9 | 0.731 | 0.231 | 0.000 | 0.654 | 11 | 0.769 |

The places-table margin `m_mg` is `min(other_a, other_b)`, the extra edits needed for a mate to
fit its best other chromosome or chromosome end; in `neighbour_contacts.py`/`contact_genome_check.py`
the maternal and paternal copies of a chromosome are treated as one sequence
(`base(chrom)` / `HOMOLOGS=1`), so `other = 9` means no alternative on another chromosome within
8 extra edits. In HG002, 57.2% of clean-arm MAPQ 0 contacts have `margin ≥ 3` and 47.1% have
`other = 9`, with `pl_mq` median 0; this is not what cross-chromosome misplacement ambiguity
would produce, and MAPQ 0 is barely distinguishable from MAPQ 1 on these measures (both have
median margin 9; 0/1 hold 1,409/1,435 clean exact contacts). It is consistent with ambiguities
within one chromosome end (maternal/paternal haplotype copies or repeat copies) that the
places-table check deliberately ignores. In CHM13 (haploid reference) MAPQ 0 is instead
dominated by cross-chromosome alternatives (`other = 0` 67.8%, median margin 0). The tables do
not contain raw multi-mapping destinations, so the haplotype-versus-repeat decomposition of the
HG002 MAPQ 0 group is not directly measured here (see What remains uncertain).

### 1.5 All-arms context (`armset = 0`, 2,000 thinning draws)

| genome | step (parent) | n | rho full | rho non-zero | non-empty / coverage | null rho mean ± sd | frac ≥ actual | z |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| CHM13 | MAPQ ≥ 1 (exact_all) | 1931 | 0.2034 | 0.2422 | 209 / 0.304 | 0.1899 ± 0.0141 | 0.176 | +0.96 |
| CHM13 | MAPQ = 0 (exact_all) | 454 | 0.0969 | 0.7475 | 17 / 0.025 | 0.1314 ± 0.0290 | 0.877 | −1.19 |
| CHM13 | margin ≥ 3 (exact_all) | 231 | 0.2069 | 0.0251 | 155 / 0.225 | 0.1177 ± 0.0313 | 0.0015 | +2.86 |
| HG002 | MAPQ ≥ 1 (exact_all) | 5433 | 0.2417 | 0.1476 | 371 / 0.462 | 0.3165 ± 0.0172 | 1.000 | −4.35 |
| HG002 | MAPQ = 0 (exact_all) | 4617 | 0.3746 | 0.2228 | 329 / 0.410 | 0.3073 ± 0.0200 | 0.000 | +3.37 |
| HG002 | margin ≥ 3 (exact_all) | 882 | 0.3933 | 0.1257 | 353 / 0.440 | 0.2059 ± 0.0289 | 0.000 | +6.48 |
| HG002 | margin ≥ 3 & MAPQ ≥ 1 (margin ≥ 3) | 482 | 0.3117 | 0.0180 | 269 / 0.335 | 0.3382 ± 0.0172 | 0.938 | −1.54 |
| HG002 | margin ≥ 3 & MAPQ = 0 (margin ≥ 3) | 400 | 0.3511 | 0.1982 | 237 / 0.295 | 0.3194 ± 0.0191 | 0.0445 | +1.66 |

The all-arm MAPQ ≥ 1 attenuation in HG002 (rho 0.2417 vs 0.3165 ± 0.0172) is present but
smaller than on clean arms, and all-arm margin ≥ 3 moves strongly above thinning in both genomes
because the PHR-flank arms dominate (round-1 §4); these are context, not the clean-arm test.

---

## 2. PHR selection change: exact reproduction and exposure decomposition

### 2.1 Exact ratios

`scripts/r2_02_phr_ratio_steps.py` loads the four committed maps
`certain/review/fin3/tab_genome/{porec,cifi,hg002hic,chm13}.npz` and reruns the published
`contact_certain_ratio.py` Setting/fit with `UNIQUE = 0, 1, 3`, extra edits ≥ 3, read weights,
arm effects, covariates and distance classes. `tables/r2_phr_ratio_steps.tsv`:

| level | U = 0 ratio (reads / eff. weight / T rows / T molecules) | U = 1 ratio | U = 3 ratio | committed match |
|---|---|---:|---:|---|
| joint (four maps) | 2.96169 (8,810 / 6,307.8 / 126,491 / 123,917) | **1.75844** (2,679 / 1,456.0 / 23,616 / 23,527) | **1.61165** (722 / 326.8 / 7,747 / 7,723) | 15/15 rows exact |
| porec | 2.01219 (4,810 / 2,730.8 / 46,822 / 44,273) | 1.34722 (1,539 / 621.0 / 4,598 / 4,511) | 0.98992 (378 / 130.4 / 1,091 / 1,068) | exact |
| cifi | 2.72441 (859 / 436.0 / 24,507 / 24,482) | 2.07089 (480 / 175.0 / 9,526 / 9,524) | 1.50255 (221 / 73.4 / 4,238 / 4,237) | exact |
| hg002hic | 3.53164 (2,402 / 2,402.0 / 31,894 / 31,894) | 1.65664 (433 / 433.0 / 4,553 / 4,553) | 3.16901 (82 / 82.0 / 1,158 / 1,158) | exact |
| chm13 | 5.44933 (739 / 739.0 / 23,268 / 23,268) | 3.53838 (227 / 227.0 / 4,939 / 4,939) | 2.05550 (41 / 41.0 / 1,260 / 1,260) | exact |

(Full precision in the TSV; all `matches_committed = True`. The simulated-molecule counts in the
TSV are those of the model T rows after the arm-pair lookup; the raw true-table replay and
verification (`tables/r2_phr_true_molecules_check.tsv`) shows columns 0–6 match the committed
npz arrays with max abs difference 0.0 for all four maps.)

### 2.2 Real-contact filter versus simulated-exposure filter

`tables/r2_phr_exposure_decomposition.tsv` crosses the real-contact array `R_U` with the
simulated-exposure array `T_V` and refits the same four-map model. Joint values:

| real filter | exposure T0 | exposure T1 | exposure T3 |
|---|---:|---:|---:|
| R0 (UNIQUE 0) | **2.96169** | **1.55166** | **0.84510** |
| R1 (UNIQUE 1) | **3.34795** | **1.75844** | 1.15429 |
| R3 (UNIQUE 3) | **5.00938** | 2.27109 | **1.61165** |

On the log scale, base → U1 attenuation is −0.5213; filtering only the exposure (R0T1) changes
log ratio by **−0.6464**, while filtering only the real contacts (R1T0) changes it by **+0.1226**
(sum −0.5238, interaction +0.0025). At U3 the base → U3 change is −0.6085; exposure only (R0T3)
is **−1.2541**, real only (R3T0) is **+0.5256** (sum −0.7285, interaction +0.1200). Per-map
rows are in the same table and show the same pattern in direction: e.g. porec R1T1 1.347 vs
R1T0 2.675 and R0T1 1.119; hg002hic R1T1 1.657 vs R1T0 3.393 and R0T1 1.528. In every assay the
real-contact filter alone raises the ratio; the exposure filter alone lowers it. The published
attenuation is therefore an exposure-model change, not a loss of similarity contrast among the
observed real contacts.

---

## 3. Whole-molecule thinning of the PHR selection change

### 3.1 Protocol

`scripts/r2_03_phr_selection_thinning.py`: for each U = 1 and 3, the pre-filter universe is the
UNIQUE = 0 real-contact set of each assay (`R0`: model contacts with their read id and weight
`1/(m(m−1)/2)` so each read weighs as one pair). Thinning is **whole molecules within each
assay**: draw reads (not individual monomer pairs) without replacement from the assay's base
read list, keep all base contacts of each drawn read with their original read weights, and
refit the four-map model with the exposure fixed at the actual UNIQUE = U simulated contacts
(`T_U`), exactly as the actual U analysis is specified. Schemes:
- `molecule_count`: same number of distinct reads per assay as the actual U analysis
  (U1: 1,539 / 480 / 433 / 227; U3: 378 / 221 / 82 / 41); 500 draws.
- `molecule_weight`: same sampling but stop at the actual retained effective weight per assay
  (U1: 621.0 / 175.0 / 433 / 227; U3: 130.4 / 73.4 / 82 / 41); 200 draws.
- `monomer_pair_weight`: comparison only — sample individual monomer-pair contact rows
  independently (ignoring read grouping) to the same retained effective weight; 200 draws.
Null fits are warm-started from the actual U fit (`limit = 60`, `tol = 1e-3`); the actual ratios
use the published default convergence and match committed values to 1e-6. Seeds:
`20270601 + 100·U + scheme_index`; every draw is in `tables/r2_phr_thinning_draws.tsv`.

### 3.2 Results

`tables/r2_phr_selection_thinning.tsv`:

| U | scheme | actual ratio | null mean ± sd | 2.5–97.5% | frac null ≥ actual | frac null ≤ actual | z | null eff. weight (actual) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | molecule_count | 1.75844 | **1.5963 ± 0.1191** | 1.348–1.823 | **0.082** | 0.918 | +1.36 | 1,777.7 (1,456.0) |
| 1 | molecule_weight | 1.75844 | **1.6496 ± 0.1487** | 1.390–1.988 | **0.200** | 0.800 | +0.73 | 1,456.0 (1,456.0) |
| 1 | monomer_pair_weight | 1.75844 | **1.6603 ± 0.1450** | 1.393–1.927 | **0.260** | 0.740 | +0.68 | 1,456.0 (1,456.0) |
| 3 | molecule_count | 1.61165 | **1.1593 ± 0.3073** | 0.647–1.818 | **0.090** | 0.910 | +1.47 | 450.3 (326.8) |
| 3 | molecule_weight | 1.61165 | **1.1973 ± 0.4376** | 0.546–2.191 | **0.155** | 0.845 | +0.95 | 326.9 (326.8) |
| 3 | monomer_pair_weight | 1.61165 | **1.1926 ± 0.5001** | 0.602–2.402 | **0.150** | 0.850 | +0.84 | 326.9 (326.8) |

There is **no attenuation beyond matched loss of real molecules**: for every scheme and both
thresholds the actual ratio lies *above* the thinning mean (between the 74th and 92nd
percentiles; `frac_null_ge_actual` 0.082–0.260). The count-matched null retains more effective weight than the actual U analysis
(1,778 vs 1,456 at U1; 450 vs 327 at U3) because the actual place filter removes some monomer
pairs inside multi-monomer reads, lowering each affected read's weight; the weight-matched null
removes this difference and gives the same qualitative result. The monomer-pair-independent
comparator is nearly identical in mean (1.660 vs 1.650 at U1; 1.193 vs 1.197 at U3) and slightly
wider in spread, so it would not change the conclusion; whole-molecule sampling is the primary
protocol as ordered.

### 3.3 Retention by similarity class: where the selective loss sits

`scripts/r2_04_phr_class_retention.py` → `tables/r2_phr_class_retention.tsv` (2,000 draws; real
contacts weighted by `rw`, simulated contacts by `tw = size_u·size_w`; classes are the placed
arm-pair similarity classes used in the fit: 0 = lower half, 1 = third quarter, 2 = most similar
quarter). Top/low retention is `(target_top / base_top) / (target_low / base_low)`; the null
samples whole molecules at the actual U retained molecule count; the monomer-pair null samples
rows at the actual retained row count.

| side | U | pooled actual top/low retention | whole-molecule null mean ± sd (2.5–97.5%) | frac null ≥ actual | monomer-pair null mean ± sd | per-map actual top/low |
|---|---:|---:|---:|---:|---:|---|
| real R | 1 | **1.469** | **1.072 ± 0.043** (0.992–1.159) | **0.000** | 1.068 ± 0.050 | porec 1.819, cifi 1.201, hg002hic 1.328, chm13 0.778 |
| simulated T | 1 | **0.558** | **0.991 ± 0.025** (0.943–1.044) | **1.000** | 0.991 ± 0.024 | porec 0.683, cifi 0.783, hg002hic 0.551, chm13 0.288 |
| real R | 3 | **1.810** | **1.171 ± 0.104** (0.981–1.385) | **0.000** | 1.141 ± 0.125 | porec 1.976, cifi 1.208, hg002hic 2.151, chm13 0.637 |
| simulated T | 3 | **0.728** | **0.994 ± 0.048** (0.901–1.091) | **1.000** | 0.994 ± 0.046 | porec 0.982, cifi 0.868, hg002hic 1.103, chm13 0.259 |

- The **real-contact** uniqueness filter does not selectively remove the most-similar molecules;
  if anything it retains top-similarity contacts preferentially relative to low-similarity ones
  (pooled top/low retention 1.469 at U1, 1.810 at U3; above all 2,000 whole-molecule null draws).
  The one exception is CHM13 U1 (0.778; null 1.005 ± 0.128; frac null ≥ actual 0.974), which is
  consistent with its small retained count (227 reads); it is the only assay where the real
  retention ratio is below 1.
- The **simulated exposure** filter is strongly and uniformly selective: the place/uniqueness
  filter removes top-similarity simulated contacts preferentially in all four assays (top/low
  retention 0.288–0.783 at U1 and 0.259–1.103 at U3, pooled 0.558 / 0.728 vs whole-molecule null
  0.991 / 0.994; frac null ≥ actual = 1.000 for both). Random whole-molecule thinning of the same
  simulated exposure would preserve the base class composition (null ≈ 1). This exposure-side
  selective removal is what lowers the fitted ratio in §2.2.

The simulated molecules are removed roughly proportionally to their row counts (e.g. joint T
molecules 123,917 → 23,527 at U1 and T rows 126,491 → 23,616; porec 44,273 → 4,511 molecules vs
46,822 → 4,598 rows), so the exposure effect is not mainly a molecular fragmentation effect; it
is the similarity-class composition of the retained simulated contacts that changes.

---

## 4. Practical qualifications

- `T` (the simulated true-contact exposure) is a model input, not observed data. The whole-molecule
  thinning in §3 is therefore an exact matched-loss test for the **observed real contacts** under
  the actual U exposure model; it is not a joint thinning of R and T. We attempted joint
  whole-molecule thinning of R and T with full refits, but random whole-molecule subsets of the
  simulated exposure make the 21 distance-class fit ill-conditioned and slow (a single U3 draw
  took 145 s with strict convergence and gave ratios varying between 3.2 and 3.9 with
  convergence/start settings); we do not report unstable joint-T refits. The exposure contribution
  is instead quantified deterministically by the R/T cross fits (§2.2) and the class-retention
  nulls (§3.3).
- `r2_phr_selection_thinning.tsv` null fits use `limit = 60`, `tol = 1e-3` (warm-started from the
  actual U fit) rather than the published default strict convergence; spot checks gave ratios
  differing by ≤2% from strict convergence, well inside the null SD (0.12–0.44). Actual ratios
  in `r2_phr_ratio_steps.tsv` use the default convergence and match committed values exactly.
- The PHR class-retention numbers use the placed-pair similarity class and the model's `tw`
  weights; they are descriptive composition diagnostics, not an exact decomposition of the
  fitted Poisson coefficient (which also includes arm effects, covariates and distance classes).
- No p = 0.05 decision rule is used; all null tails are reported as fractions of draws and z
  values.

---

### Files (round 2)

Scripts (`reconciliation/lanes/B/scripts/`): `r2_phr_true_molecules.py`,
`r2_phr_lib.py`, `r2_01_flank_mapq1.py`, `r2_02_phr_ratio_steps.py`,
`r2_03_phr_selection_thinning.py`, `r2_04_phr_class_retention.py`, each with adjacent `.log`.

Tables (`reconciliation/lanes/B/tables/`): `r2_mapq1_thinning.tsv`, `r2_joint_strata.tsv`,
`r2_mapq0_margin_crosstab.tsv`, `r2_mapq0_diagnostics.tsv`, `r2_phr_true_molecules.npz`,
`r2_phr_true_molecules_check.tsv`, `r2_phr_ratio_steps.tsv`,
`r2_phr_exposure_decomposition.tsv`, `r2_phr_selection_thinning.tsv`,
`r2_phr_thinning_draws.tsv`, `r2_phr_class_retention.tsv`.
Commands: `reconciliation/lanes/B/commands.log` (round-2 block appended).

---

**What this establishes**

1. **MAPQ ≥ 1 is an exceptional attenuating selection in HG002 clean arms.** Exact window:
   737 contacts, rho 0.0558 vs count-matched thinning mean 0.1442 ± 0.0239 (z = −3.69,
   5,000/5,000 draws at or above actual, i.e. frac_null_ge_actual = 1.000). Readable base: 612, rho 0.0510 vs 0.1266 ± 0.0247
   (z = −3.06; vs exact parent 0.1397 ± 0.0273, z = −3.25). The attenuation is in positive-cell
   correlation (0.0959 vs null 0.1527 ± 0.0387) and not occupancy (309 non-empty vs null
   310.5).
2. **The MAPQ = 0 complement carries the association in HG002 clean arms.** 698 contacts, rho
   0.2168 vs null 0.1431 ± 0.0253 (z = +2.92; 0.14% draws ≥ actual). Within the 877 margin ≥ 3
   contacts, the MAPQ = 0 399 have rho 0.1889, positive-cell rho 0.2009 (null within margin ≥ 3
   0.1265 ± 0.0282 and 0.0892 ± 0.0501), while the 478 MAPQ ≥ 1 have rho 0.0742 and a
   near-zero positive-cell rho 0.0080 (null 0.1321 ± 0.0255 and 0.0949 ± 0.0443). In CHM13,
   MAPQ ≥ 1 is not exceptional (0.0983 vs 0.0966 ± 0.0135), and the margin ≥ 3 × MAPQ = 0
   stratum contains only 3 contacts.
3. **HG002 MAPQ 0 on clean arms is not cross-chromosome ambiguity for most contacts.** 57.2% of
   clean-arm MAPQ 0 contacts have places-table margin ≥ 3 (median 9), 47.1% have `other = 9`
   (no alternative on another chromosome within 8 extra edits), and only 9.0% have `other = 0` —
   nearly the same as MAPQ 1 (64.6%, 56.7%, 7.5%). HG002 MAPQ is near-binary (0/1 hold
   1,409/1,435; MAPQ ≥ 2 = 26 = 1.81%), consistent with within-chromosome (haplotype/repeat)
   ambiguity rather than ambiguity between chromosome arms. CHM13 MAPQ 0 is the opposite:
   67.8% `other = 0`, median margin 0, only 5.1% margin ≥ 3.
4. **The published PHR ratio attenuation reproduces exactly and is exposure-driven.** Joint
   UNIQUE = 0 → 1 → 3 ratios are 2.9617 → 1.7584 → 1.6117 (all per-map and joint committed
   values reproduced to 1e-6). Filtering only the simulated exposure lowers the ratio
   (R0T1 1.552, R0T3 0.845); filtering only the real contacts raises it (R1T0 3.348, R3T0
   5.009). On the log scale the exposure change accounts for the whole attenuation (and the real
   filter partly offsets it).
5. **Whole-molecule thinning of the real contacts does not reproduce the attenuation.** At
   matched molecule counts the null means are 1.596 ± 0.119 (U1) and 1.159 ± 0.307 (U3); the
   actual ratios 1.758 and 1.612 lie above the null means (frac null ≥ actual 0.082 and 0.090).
   Weight-matched and monomer-pair-independent comparators agree. Similarity-class retention
   confirms why: the UNIQUE real-contact selection retains top-similarity molecules preferentially
   (pooled top/low retention 1.469 / 1.810 vs whole-molecule null 1.072 / 1.171; frac null ≥
   actual 0.000), whereas the UNIQUE simulated-exposure selection removes top-similarity simulated
   contacts preferentially (0.558 / 0.728 vs null 0.991 / 0.994; frac null ≥ actual 1.000). The
   selective removal is in the simulated exposure used for reassignment, not in the observed
   real molecules; whether those removed simulated contacts correspond to misplaced or genuine
   contacts is the question for Lane C.

**What remains uncertain**

1. **HG002 MAPQ 0 origin.** The places table collapses maternal/paternal homologues as one
   chromosome and records only the best alternative's extra edits, not the alternative's
   identity; the data here cannot separate same-chromosome haplotype ambiguity from repeat-copy
   ambiguity within the same chromosome end. A read-level multi-mapping audit (or haplotype-aware
   placement of HG002 reads) is needed to attribute HG002 MAPQ 0/1.
2. **Whether the MAPQ = 0 association is biological or a residual mapping/haplotype artifact.**
   In HG002 the association sits in MAPQ 0 contacts that are sequence-level confident at the
   chromosome level, but that only rules out *cross-chromosome* ambiguity; it does not establish
   correct unique placement or physical ligation. CHM13 MAPQ 0 is uninformative (59 contacts,
   12 non-empty). All clean-arm estimates still have wide arm-bootstrap uncertainty (round 1:
   bootstrap SD ≈ 0.07–0.09, 95% interval ≈ 0.3 wide) and small contact counts.
3. **The PHR exposure filter is a model input.** The R-only thinning shows the observed real
   molecules do not attenuate beyond matched loss under the actual T_U exposure, and the R/T
   cross fits show the exposure change drives the published attenuation. A jointly thinned
   exposure (R+T whole-molecule) full refit was not stable with the 21 distance classes and is
   not reported; a calibrated neutral background or planted-contact simulation with the same
   exposure construction (Lane C) is needed to say whether the place-filtered simulated contacts
   are predominantly misplaced or genuine contacts, and whether the revised PHR ratio's
   attenuation is an appropriate correction.
4. **PHR uncertainty at stricter selection.** UNIQUE = 3 retains only 722 reads and 326.8
   effective weight in total (porec 378 reads/130.4 weight; chm13 41/41); the whole-molecule null
   SD is 0.31 (count-matched) to 0.44 (weight-matched) and the 2.5–97.5% interval spans roughly
   0.65–1.82 (or 0.55–2.19). Per-map U3 ratios are correspondingly uncertain (porec 0.99, cifi
   1.50, hg002hic 3.17, chm13 2.06); the joint point estimate 1.612 should not be read as a
   precise effect size.
5. **The count-matched real null retains more effective weight than the actual U analysis**
   (1,778 vs 1,456 at U1; 450 vs 327 at U3) because the actual place filter splits multi-monomer
   reads; the weight-matched null removes this difference and agrees qualitatively. Whole-molecule
   thinning cannot simultaneously match read count and effective weight when the selection removes
   individual monomer pairs inside reads; both are reported.
