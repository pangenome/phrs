> **Note (2026-12-31, operator ruling L15/L16).** This verdict was written using the per-arm-effect model as the conditional control. The operator ruled the per-arm effect not a valid control (conditioning on an arm's total contact is conditioning on the outcome under the hypothesis). Marginal (no per-arm effect) estimates are primary: six-genome flank 1.551 / 1.740 (0–100 / 100–600 kb) and four-map PHR 3.110/2.746/2.210 … 2.226/1.479/1.001. Revised verdict: association established, attribution/localization open. See REPORT.md and LEDGER L15–L16.

## What round 2 settled

**The original human association is highly susceptible to misplacement; the remaining association is smaller, reproducible, and not demonstrably localized to PHRs. The mouse masking result is real, but its interpretation as meiotic proximity is poorly supported.**

Paths below are relative to `reconciliation/lanes/` unless otherwise specified.

### Human flanks

- **Coordinates and exclusions are reconciled.** In CHM13/HG002 order, the original correlations of 0.533/0.524 become 0.202/0.342 with exact windows, 0.101/0.160 after excluding fully PHR-covered flanks, and 0.110/0.143 at margin ≥3. The remapped-midpoint convention gives 0.110/0.146; two additional HG002 contacts explain the membership difference. The variable bin overhang and the definition of clean arms are now correct. Removing partial-overlap arms increases the six-genome near-window correlation slightly, from 0.176 to 0.182; removing Xq reduces it to 0.149. Neither explains the residual. (`A/report_r2.md`, §§1, 3.4–3.5.)
- **The HG002 MAPQ exception is confirmed.** MAPQ ≥1 gives 0.0558 versus count-matched thinning 0.1442 ± 0.0239; MAPQ zero gives 0.2168. Within the 877 finite-weight margin-3 contacts, the split is 0.0742 versus 0.1889. This is not a simple consequence of losing contacts. However, the other five genomes average 0.174 versus 0.126 in the corresponding remapped strata. HG002 is exceptional, not a general explanation of the six-genome result. (`B/tables/r2_mapq1_thinning.tsv:60,68–69`; `A/report_r2.md:116–122`.)
- **The localization test has been performed.** The 3,010 genome-by-arm-pair rows per band are matched, and D corrected the eligible universe to 33 arms, with grouped cross-validation by the 517 biological pairs.

| Distance from PHR | Margin-3 contacts | Mean balanced ρ | Same direction, MAPQ ≥1, ρ | No-arm ratio | Full ratio, chromosome bootstrap 95% |
|---|---:|---:|---:|---:|---:|
| 0–100 kb | 10,057 | 0.176 | 0.098 | 1.551 | 1.110 (0.841–1.688) |
| 100–600 kb | 127,305 | 0.199 | 0.188 | 1.740 | 1.138 (0.909–1.631) |
| 600–1000 kb | 49,746 | 0.117 | 0.125 | 1.484 | 0.996 (0.734–1.520) |

The middle-minus-near log-ratio contrast is +0.025 (chromosome interval −0.191 to +0.214); far-minus-near is −0.109 (−0.324 to +0.089). The grouped out-of-fold ratios are 1.061 and 1.077 in the first two bands. There is **no demonstrated near-window peak**, not proof of distance invariance. (`D/tables/r2_distance_interaction.tsv:2–36`, `r2_crossfit_grouped.tsv:2–7`.)

### Artifact and neutral models

The cis-only simulation can generate the original correlation, but cannot explain the margin-filtered flank maps. C's three-seed replay gives 0/521 and 2/290 simulated margin-3 survivors before the missing overlap correction discussed below, versus 247/447 and 884/1,064 real. The high-similarity 10q–4q and 1p–8p contacts largely disappear; low-similarity 12q–4p retains five and thirteen contacts.

The flank planting is useful: among correctly placed, own-edit-eligible contacts, 467/505 and 221/246 survive margin 3. That is very different from planting inside PHRs. The PHR calibration cannot simply be applied to flanks.

C's ordinary-trans arm model is a substantially better competitor. At margin 3 it predicts 10,118 held-out contacts against 10,057 observed, including 2,676 against 2,764 in its top class. Adding continuous similarity improves held-out log likelihood by 11.2; categorical similarity worsens it by 9.4. At 100–600 kb both additions worsen prediction. The gain at margin zero was 187.9. A broad arm-propensity explanation is therefore credible; the small additional near-band predictive value should not be erased. (`C/r2_tables/neutral_cv.tsv:26–37,74–85`.)

### Human PHRs themselves

B and D independently reproduce the revised model:

| Four-map read-weighted selection | All arms | No acrocentric p | Also no X/Y |
|---|---:|---:|---:|
| Joint extra edits ≥3 | 2.962 | 1.990 | 1.512 |
| Also per-mate margin ≥1 | 1.758 | 1.223 | 0.969 |
| Also per-mate margin ≥3 | 1.612 | 0.965 | 0.665 |

The last-column intervals are respectively 0.961–2.377, 0.672–1.399 and 0.176–2.509. Across all arms the retained reads fall from 8,810 to 2,679 to 722; summed read weights from 6,308 to 1,456 to 327. Simulated reassigned weight falls from 50.8% to 0.58% to zero. These are materially different selection and measurement regimes, not three estimates with interchangeable precision.

B's crossed fits are revealing: filtering only real contacts gives 3.348/5.009 at U1/U3; filtering only simulated exposure gives 1.552/0.845. Thus the **all-arm fitted attenuation depends strongly on changing the simulated measurement model**. Merely deleting similar observed contacts is not its explanation.

### Mouse

Both round-1 observations survive, now with a much stronger connection between the original cells and the read diagnostics.

- On the same 318 diploid arm pairs, unmasked stage correlations are 0.3878/0.5656/0.6210/0.3353; masking gives 0.8036/0.8066/0.7903/0.8007. Masking strengthens the pooled association while largely eliminating the stage pattern. (`E/tables/mantel_unmasked_on_satpairs.tsv:2–5`.)
- After correcting zero exposure, the haploid masked raw-rate correlations are 0.674–0.739, not 0.275–0.345. Same-direction correlations are 0.112–0.339, not uniformly zero.
- On matched haploid leptotene cells at 20 kb, real versus far is 0.8792 versus 0.7150 (120 pairs); real versus near is **0.8165** versus 0.5720 (187 pairs). The 50-kb comparisons are much closer, on only 36/54 pairs. The current cis-only controls do not quantitatively reproduce the 20-kb result.
- In the original diploid reference, only **580/26,945** exact-PHR retained-bin read pairs have the same telomere direction. Opposite-direction correlations are 0.782–0.829; same-direction correlations 0.034–0.198. Among the 15 targeted cells, 27/3,393 have the same direction, 23 also meet the 1-kb criterion, and 97.4% have minimum MAPQ ≤1. The eight leading pp cells have **one same-direction read in 1,243**; the four informative qq cells have six in 454. This is strong evidence against ordinary, randomly oriented trans ligations dominating those measurements. (`E/tables/r2_diploid_raw_mantel.tsv:14–25,46–57,78–89,110–121`; `r2_target_cell_summary.tsv:2–16`.)

## What remains

**The neutral human model has not passed the full predictive test.** C compares observed count ranks with ranks of fitted expected rates, not replicated count maps with the same sampling noise and zeros. Its distance-transfer model explicitly rescales to the observed near-band total (`C/scripts/r2_09_summaries.py:145–153`). It predicts composition, not absolute depth. Even the illustrative 12q–4p pair has five and thirteen contacts against fitted expectations of 0.62 and 1.67. This is evidence of residual pair structure, not necessarily similarity preference. Joint prediction of occupancy, direction, selection and counts remains incomplete.

Conversely, positive continuous coefficients in all six genomes and excesses of 12–64% under C's low-similarity-only training deserve preservation. But D shows why extrapolating arm effects from dissimilar partners can be unstable. Conditioning can remove genuine biological hub structure as well as technical confounding.

**The PHR attenuation experiment is only partially resolved.** D's positive R=3 model predicts persistent ratios, e.g. 2.86→3.09→3.79 outside acrocentric p and X/Y, unlike 1.51→0.97→0.67 observed. That challenges a uniform, correctly calibrated threefold effect. But D reloads each filtered map, refits its null and draws a new population for each U (`D/scripts/r2_known_attenuation.py:87–103`; `r2_four_map_fit.py:375–422`). Common seeds do not make these nested molecular observations. Neither R=1 nor R=3 reproduces the complete trajectory; matching one attenuated cell does not validate the neutral model.

There is also a material **arm-set reversal** absent from B's interpretation. The observed weighted top/low count ratio rises from 0.433→0.636→0.783 across all arms, but **falls from 2.015→1.447→1.318 outside acrocentric p and X/Y**. Relative top/low retention there is 0.718 and 0.654, below one in every assay at both thresholds. These are composition diagnostics, not fitted density ratios. The all-arm exposure decomposition cannot be generalized to the manuscript's principal restricted population. (`D/tables/r2_four_map_retention.tsv:10–13,22–25,34–46`.)

**Mouse has a particularly informative unresolved exception.** The two proposed residual pp cells are not independent evidence for a broad ligation signal. Of their 509 retained pairs, 358 have the same direction. Inspection of `E/tables/r2_extra_exposed_cell_reads.tsv` shows:

- **355/361** involving `chr12_MATERNAL` at 960,000–996,630 have the same direction.
- **3/148** elsewhere do.

The individual coordinates show apparent anti-diagonals: for example, chr11 positions 57,030→69,896 correspond to chr12 positions 978,929→966,166; chr18 positions 27,301→32,884 correspond to chr12 positions 972,294→967,251 (lines 41–76, 529–531). Both cells have minimum MAPQ ≤1 throughout, and none of their 91 haploid-remap matches preserves the same arm pair. This suggests testing inverted homology and short-cis alternatives. It is not proof of either.

The threshold result is also largely pooled: at ≥10 bin pairs the within-pp same-direction correlations are only 0.169/0.006/0.042/0.084. Re-ranking the 55 eligible cells after removing the two candidates gives approximately 0.198/0.022/0.016/0.174 instead of 0.341/0.194/0.164/0.318. The candidates matter, but neither their pooled orientation nor their removal identifies a ligation mechanism.

## Verdict

**Human:** substantial sequence-dependent misplacement plus ordinary trans contacts is the leading explanation of the original strong measurement. That mixture with an additional modest genuine association remains plausible. The broad marginal association is reproducible; preferential physical proximity attributable to PHR similarity, especially outside acrocentric short and sex-chromosome arms, is not established. Preserve the positive all-arm model result and its sensitivity. Drop both the original general proximity claim and any assertion that the residual is entirely technical or precisely zero.

The revised manuscript's estimates that most nominal PHR contacts are false have independent orientation and distance arguments, not merely the flank simulations. They should be described as **conditional on those assumptions**, not direct counts of errors. The direction mixture and independent-placement assumptions are explicit in `submission/paper.tex:1089–1092,1124–1135`.

**Mouse:** the original stage-dependent interpretation, especially a bouquet-specific interpretation, should be withdrawn. The masked correlation is genuine as a map statistic, but strongly associated with artifact-like molecules even in the original diploid target cells, including qq. The haploid minor-satellite diagnostic remains compelling for its own population; it does not explain every masked cell. Neither preferential meiotic proximity nor its absence has been demonstrated. Removing the biological claim is justified; withholding the actual masked reanalysis from the response is not.

## Next observation (if any)

I recommend one bounded follow-up, ranked as follows:

1. **Human: test the restricted-arm attenuation on common support and one nested population.** Repeat B's real/exposure crossing in mode 2, with the actual joint-edit filter and both native and common supported cells. Fit support shrinks from 1,899→1,840→1,309 assay-pair cells there. Use the existing simulated molecular IDs to generate one population under neutral, modest positive (approximately 1.5), and heterogeneous/arm-class-specific alternatives, then follow those same molecules through U0/U1/U3. Compare joint changes in retained weight, reassignment and fitted ratios. This directly tests whether the observed restricted-arm attenuation is unusual under a plausible positive model.
2. **Mouse: test the concentrated chr12 exception.** Recover the complete overlapping cooler bins, reconcile their balanced contributions to the original matrix, and check the candidate reads for local inverse homology, same-chromosome placement and overlap against same-library short-cis controls. Persistence across independently placeable molecules without the coordinate anti-diagonal would strengthen a biological interpretation; reconstruction as short-cis pairs would weaken it considerably.
3. **Human flank, inexpensive model check:** generate held-out count maps from the arm-only and added-similarity fits, comparing occupancy, count ranks, directional strata and between-band contrasts, not just expected rates. Reuse biological-pair folds.

No further general filter ladder or repeated Mantel reproduction is warranted. If these checks remain inconclusive, the remaining causal distinction is not identifiable from the available maps alone.

## Proposed wording

**Abstract:** “Human contact maps show an association between subtelomeric sequence similarity and apparent contact, but read misplacement and sensitivity to chromosome-arm composition prevent us from establishing preferential proximity of similar chromosome ends outside the acrocentric short arms and sex chromosomes.”

**Results:** “The fitted contact-density ratio between the most and less similar arm pairs was 2.96 (95% interval 1.65–5.31) across four maps, falling to 1.51 (0.96–2.38) after excluding acrocentric short arms and sex chromosomes and to 0.97 (0.67–1.40) with the additional requirement that each piece fit its assigned arm better than alternatives; adjacent flanks showed no demonstrable near-specific excess.”

**Response letter:** “We reproduced the original human flank association, but simulations showed that misplacement can generate it, and the restricted-arm association was sensitive to placement criteria and arm-level adjustment. In mouse, masking satellite-rich bins increased the correlation to 0.790–0.807 on the same 318 arm pairs across four stages, but removed the pronounced stage pattern, and the recovered supporting reads had strongly non-random orientations and low placement confidence; we therefore withdrew the meiotic proximity interpretation.”

## Remaining errors / cautions

- **A:** The claim that all-contact top/low ratios have the same distance ordering as balanced ρ is wrong: 1.98/1.81/1.55 peaks near, unlike the margin-3 ratios. MAPQ ≥1 does not establish accurate placement, nor does margin 9 identify homolog ambiguity. Near MAPQ-zero share *among margin-3 contacts* is 27.3%, versus 29.3% and 29.8% farther inward, contrary to D's summary. (`A/tables/r2_stratum_summary.tsv:8,35,98,215,242,305,422,449,512`.)
- **B:** The simulated class-retention analysis omits `tx >= 3` and indexes true rather than placed classes (`B/scripts/r2_phr_lib.py:59–70`; `r2_04_phr_class_retention.py:23–33`; compare `scripts/hic/contact_certain_ratio.py:65,94–95`). Its 126,491 U0 rows are not the 65,503 model-eligible rows. Recompute the 0.558/0.728 simulated retention contrasts before using them mechanistically. Also, real-only filtering does not raise every assay's ratio: CiFi falls 2.724→2.574→2.105, and HG002 H​i-C falls at U1. Thinning with the actual filtered exposure fixed is not an unconditional test of information loss.
- **C:** Both simulated HG002 margin-3 survivors (`sim_contact_margins.tsv:614,742`) share ≥30 aligned bases between opposite-strand mates (`sim_read_table.tsv:1642–1643,1904–1905`) and would fail the real overlap rule (`scripts/hic/contact_copies.py:22–26`). The replay did not apply it. Recompute denominators; neither survivor remains among those candidates. Margin ≥1 totals **18**, not 11. Do not call elimination a mathematical certainty.
- **C:** All 20 supposedly incorrect HG002 flank placements in `flank_plant_margins.tsv:511–772` join the same base arm across homologs, hence are ineligible trans contacts. The 580/371 initial placement counts also include same-arm assignments. The 92.5%/89.8% survival fractions are conditional; end-to-end correct retention is 77.8%/55.3%. Keep C's genome-specific similarity thresholds distinct from A/D's global thresholds. HG002's 74.3% top-class retention is much closer to the planted flank value than to cis-only retention; calling it predominantly misplacement on that comparison alone is unwarranted.
- **D:** The distance-bootstrap table in the report miscopies some intervals: near full arm interval is **0.837–1.871**, near no-arm **0.979–2.580**, middle no-arm **1.010–2.932** (`r2_distance_interaction.tsv:2,6,16`). U3 mode 2, not U1, is the lowest observed ratio. Cross-fit intervals hold out-of-fold offsets fixed. Report “no demonstrated localization,” not “the association is not PHR-local.”
- **E:** The new permutation routines shuffle pair rows, not chromosome-arm labels; their null quantiles are not confidence intervals (`E/scripts/r2_diploid_exposure_mantel.py:39–57` and analogous routines). Do not use the reported residual p-values as arm-aware evidence. Round 1's ≥5 threshold used **mean** exposure per sequence pair; round 2 uses **summed** exposure, explaining 26 versus 128 cells. The four candidate fractions are stage totals, not individual runs. The qq target range is 18–287, not 18–924. The targeted extraction uses exact PHR endpoints rather than all contacts in overlapping bins (`r2_extract_diploid_phr.py:146–189`; `scripts/mouse/satmask/seqlevel_masked.py:55–69`).
- **Manuscript and response:** Replace “cannot come from a misplaced read” (`submission/paper.tex:1142`) with a description of the placement criterion. Replace “only 67 contacts can be ligations” with “67 contacts met the combined placement, satellite and cut-distance criteria; 35 had the same direction.” “Not both on minor satellite” is not “outside this satellite” (`response/RESPONSE_LETTER.md:410–414`).