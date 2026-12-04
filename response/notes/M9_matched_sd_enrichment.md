# M9 matched SD control for the CHM13 copy-number-aware enrichment (Referee #1, major point 9)

Referee #1 asked whether the PHR ontology enrichments are specific to PHRs or generic to duplicated sequence of the same identity, length and copy number, with copies collapsed to families.
We ran the paper's V7 enrichment code, unchanged, with the matched non-subtelomeric segmental duplications (SDs) from R1-M5 as the target set, and compared the result with the PHR result.
Companion note on family dependence of the PHR result: `/home/guarracino/git/phrs/response/notes/M9_enrichment_dependence.md`.

## Final control set (caliper 0.25), used in the paper

On 2026-12-03 we made the enrichment control and the contact control use one set: `chm13_msd_cen_c0.25.pairs.tsv` (md5 f2946e80fc661f336e52112a6e4f0589), the CHM13 set of the contact control (R1-M5).
Job 2938154 (`m9_matched_sd_enrichment.sbatch IN OUT chm13_msd_cen_c0.25.pairs.tsv`), outputs in `/moosefs/guarracino/HPRCv2/PHR_III/matched_sd/m9_enrichment/out.2938154`, compact copies in `/home/guarracino/git/phrs/scripts/ci/m9_matched_sd_enrichment.{comparison.tsv,summary.json,log}`.
Control target: 137 loci (74 interstitial, 63 pericentromeric, 23,055,442 bp), 0 overlapping PHR intervals, K = 357 copies from 135 families, 272 supported terms.
17 of the 209 PHR terms are also supported in the control (15 through SEPTIN14, 2 through WASHC1), 192 are PHR-only.
Spermatid development (GO:0007286) in the control: 8 of 357 copies, all SEPTIN14, fold 5.13, p = 2.5e-4, BH q = 0.012, Holm 1.0 (not supported), against 19 of 187 PHR copies, fold 25.4.
Zygotic genome activation (R-HSA-9819196) in the control: 2 of 357 copies (1 DUX4), fold 1.57, p = 0.37.
After leave-largest-family-out, 0 of 209 PHR terms and 5 of 272 control terms survive.
SD_PHR check: 208 of 209 PHR terms among 212.
The V7 rerun gate gave the same result as job 2926764 (all counts and decisions equal, TERM_RESULTS.tsv.gz differs only at rounding).
The sections below describe the first run on the caliper 0.5 set (job 2926764), which the paper no longer uses.

## Answer in one paragraph

We reproduced the published V7 PHR run (209 supported terms, all 18 validation checks PASS, every count and every decision identical to the committed table).
With the 192 matched control SD loci as target (430 ontology-eligible gene copies, against 187 for PHRs), the same test and the same rule (BH q <= 0.05 within collection and global Holm p <= 0.05) support 305 terms.
Only 24 of the 209 PHR terms are also supported in the control SDs, and 185 of 209 are PHR-only.
In PHRs the 24 shared terms are dominated by SEPTIN14 (21 terms), WASHC1 (2) and CIC (1). The control SDs carry 10 SEPTIN14 copies and 8 CIC copies, and they reach the 2 WASHC1 endosome terms through SNX18 (20 copies).
The DUX4 terms (72 of 209, including zygotic genome activation, R-HSA-9819196, 65 of 187 PHR copies, p = 2.3e-118) are PHR-only: the control SDs hold 1 DUX4 copy, and zygotic genome activation reaches 4 of 430 copies there (fold 2.6, p = 0.070, Holm 1.0).
Spermatid development (GO:0007286) is not PHR-specific in kind: 10 of 430 control-SD copies carry it, all SEPTIN14 (fold 5.4, p = 3.0e-5, BH q = 0.0017), but it fails the global Holm step there (Holm 0.93), against 19 of 187 copies, fold 25.4 and Holm 7.8e-16 in PHRs.
Olfactory terms are significant in neither set (sensory perception of smell, GO:0007608, 7 of 187 PHR copies, p = 0.0037, Holm 1.0, and 7 of 430 control copies, p = 0.17).
After leave-largest-family-out (the M9 rule), 0 of 209 PHR terms survive (1 of 209 if we also remove the family from the background) and 6 of 305 control-SD terms survive (6 of 305 with background removal).
So both sets are driven by a few amplified families, and they are driven by different families: the specific PHR content is which families are amplified at chromosome ends (DUX4, DDX11, WASHC1, WBP1L, IL9R, RPL23A), not a functional property that survives collapsing copies into families.

## Inputs

| input | path | md5 |
|---|---|---|
| V7 code | `/home/guarracino/git/phrs/paper_prep/_brainstorming/chm13_copy_enrichment/ontology_v7/v7_copy_enrichment.py` (sha256 cdd4ef41...) | 3431113ed380f02b90b069479d8d9191 |
| committed V7 table | `/home/guarracino/git/phrs/paper_prep/_brainstorming/chm13_copy_enrichment/ontology_v7/TERM_RESULTS.tsv.gz` (sha256 eaf8c87b...) | af57abe9e4cd5656cba8c2520ab57669 |
| frozen hypotheses (31,235) | `/home/guarracino/git/phrs/paper_prep/_brainstorming/chm13_copy_enrichment/ontology_v6/FROZEN_HYPOTHESES.tsv.gz` | 4e82da133d754594ca6de985731b4783 |
| V6 copy map (61,312 copies) | git blob 640e4289 in `octopus01:/moosefs/erikg/phrs` (`ontology_v6/GENOMEWIDE_SOURCE_MAP.tsv.gz`, sha256 b4e5eac7..., equal to the V6 audited manifest) | cfdd86e398dac2b16ee2137d7dd2110f |
| V6 copy-term edges | git blob ed2f318a in `octopus01:/moosefs/erikg/phrs` (`ontology_v6/PHYSICAL_COPY_TERM_EDGES.tsv.gz`, sha256 b6c03aed..., equal to the V6 audited manifest) | dfc0bab159b687969e5c63d00290b959 |
| V6 contributor ledger and release manifest | git blobs a0782a23 and e7983daa in `octopus01:/moosefs/erikg/phrs` | checked by V7 itself (sha256 f4d65ac4...) |
| PHR intervals used by V7 (37) | `git show f1475fd^:data/chm13.phrs.bed` (sha256 03cc73f0..., the V6 manifest value) | 29809854c31ca6d31620e788c97f04de |
| matched SD pairs | `/home/guarracino/git/phrs/paper_prep/_brainstorming/matched_sd_control/chm13_msd_cen_c0.5.pairs.tsv` = `octopus01:/moosefs/guarracino/HPRCv2/PHR_III/matched_sd/chm13_msd_cen_c0.5.pairs.tsv` | fc8fc359b36d3a5a0a6f718b0648e459 |
| matched SD loci list | `/home/guarracino/git/phrs/paper_prep/_brainstorming/matched_sd_control/chm13_msd_cen_c0.5.loci.txt` (same md5 on moosefs) | 7114e1dee3ea3ab92d6e635904bf2504 |

Three facts about the inputs we had to establish first.
1. The large V6 ledgers that V7 reads were removed from the repository history on 2026-07-17 (`/home/guarracino/git/phrs/paper_prep/_brainstorming/chm13_copy_enrichment/ARTIFACT_ARCHIVE.md`), and the backup repository `ekg/phrs-backup` is not reachable with our GitHub account. We took them from the git history of the moosefs mirror `octopus01:/moosefs/erikg/phrs` by blob id, and their sha256 equal the V6 audited manifest.
2. The current `/home/guarracino/git/phrs/data/chm13.phrs.bed` has 38 intervals (commit f1475fd, 2026-11-18, added chr13:2544-502543). V6 and V7 used the 37-interval version, so we used that one. Our midpoint and overlap membership recomputed from it equals the frozen `phr_midpoint_cn` and `phr_any_overlap_cn` columns in 61,312 of 61,312 copies.
3. The matched set named in the request, `chm13_msd_cen_c0.5`, has 240 loci (48 PHR, 192 control: 114 interstitial, 78 pericentromeric, 26,936,160 bp), not 230 (48 PHR, 182 control). The 230-locus set is the earlier `chm13_msd_noacro_c0.5.loci.txt` on moosefs (2026-11-26 11:00 MST). The cen_c0.5 set is the one used for R1-M5 (158 of 347 PHR pairs matched, 426 control pairs). Its balance file gives matched PHR pairs vs controls as identity 0.9536 vs 0.9507, log10 length 3.986 vs 3.939, log2 copies 4.011 vs 3.947 (the numbers 0.9539 vs 0.9511, 3.970 vs 3.917, 4.000 vs 3.934 belong to the 230-locus set). We took the control intervals from the pairs table (0-based BED coordinates, set = control), not from loci.txt (1-based region strings), and checked that the two describe the same 240 loci.

## Method, and why it is the faithful equivalent

The final paper result is V7, not the coordinate-randomization engine `COPY_engine.py`.
`/home/guarracino/git/phrs/paper_prep/_brainstorming/chm13_copy_enrichment/ontology_v7/V7_RUN_PROTOCOL.md` defines it as an exact finite-population test with no randomization, no interval placement and no seed.
For each frozen (collection, relation, term) hypothesis, K is the number of ontology-eligible gene copies whose midpoint lies in the target, a is how many of them carry the term, and the p-value is the hypergeometric upper tail against the complete set of 31,966 eligible CHM13 copies.
Because V7 never moves the target blocks, nothing in it assumes telomere-anchored blocks, and the interstitial SDs need no new null.
The faithful equivalent is therefore the same function with a different target membership, and that is all we changed.
`/home/guarracino/git/phrs/scripts/ci/m9_matched_sd_enrichment.py` imports `v7_copy_enrichment.py` and calls its `infer_term_results` unchanged, after replacing the `phr_midpoint_cn` and `phr_any_overlap_cn` columns of the frozen copy map with membership in the target intervals, computed with the V6 join rule (midpoint (start0 + end0) // 2 inside [start, end), any overlap for the sensitivity).
The background is the full complement of the target, as in V7 (the 187 PHR copies sit in the background of the SD test, and no copy is in both targets).

We ran three targets through the same code.

| target | intervals | bp | gene copies (midpoint) | ontology-eligible copies K | families in K |
|---|---|---|---|---|---|
| PHR (V7) | 37 | 6,014,981 | 402 | 187 | 39 |
| SD_CTRL, matched non-subtelomeric SD loci | 192 | 26,936,160 | 1,088 | 430 | 156 |
| SD_PHR, SEDEF SD loci overlapping PHRs in the same matched table | 48 | 5,539,570 | 404 | 187 | 35 |

SD_PHR is the like-for-like check that an SD-defined target gives the PHR answer: 208 of its 212 supported terms are PHR terms, with the same largest family in all 208.

Family collapse follows `/home/guarracino/git/phrs/response/notes/M9_enrichment_dependence.md` exactly: family = `functional_source_id`, for every hypothesis with a > 0 we remove the target copies of its largest family (ties to the smallest id), recompute p = P[X >= a - aF | N, M, K - KF], then BH within collection and global Holm over all 31,235 rows.
Our implementation reproduces the M9 numbers on PHRs (0 of 209 survive, 30 nominal, 2 at BH).
Because the copy-term edge table is now available, we also ran the symmetric version that M9 could not compute, which removes the family from the background as well: p = P[X >= a - aF | N - GF, M - mFT, K - KF].

## Commands and jobs

Times are MST (UTC-0700). Cluster logs carry UTC.

```
# stage inputs (5.5 MB) from the local repo
scp -rq <scratchpad>/m9in octopus01:/moosefs/guarracino/HPRCv2/PHR_III/matched_sd/m9_enrichment/in
# submit
ssh octopus01 sbatch -D /moosefs/guarracino/HPRCv2/PHR_III/matched_sd/m9_enrichment \
  --output=/moosefs/guarracino/HPRCv2/PHR_III/matched_sd/m9_enrichment/logs/m9sd.%j.log \
  /moosefs/guarracino/HPRCv2/PHR_III/matched_sd/m9_enrichment/in/m9_matched_sd_enrichment.sbatch \
  /moosefs/guarracino/HPRCv2/PHR_III/matched_sd/m9_enrichment/in /moosefs/guarracino/HPRCv2/PHR_III/matched_sd/m9_enrichment
```

The sbatch script is `/home/guarracino/git/phrs/scripts/ci/m9_matched_sd_enrichment.sbatch` (partition allnodes, octopus05-07 excluded, 1 CPU, node-local `/scratch/guarracino/tmp/phrs/m9sd.<job>`, Python 3.11.14 from `/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14`).
It stages the V6 blobs, checks their sha256 against the V6 audited manifest, reruns `v7_copy_enrichment.py run` in a copy of the repository layout, compares every V7 output with the committed manifest, then runs the three targets.

| job | submitted | state | what happened |
|---|---|---|---|
| 2926763 | 2026-12-02 15:57:33 MST | FAILED after 2 min 25 s (octopus08) | V7 rerun PASS, all three targets computed, then our own gate stopped the job because the gzip content of the PHR table was not byte-identical to the committed one (see below) |
| 2926764 | 2026-12-02 16:00:12 MST | COMPLETED in 2 min 58 s (octopus08), ended 16:03:11 MST | same run with the gate changed to integer cells and decisions identical, p and q equal to a relative 1e-9 |

Outputs: `octopus01:/moosefs/guarracino/HPRCv2/PHR_III/matched_sd/m9_enrichment/out.2926764/`.
The per-target tables stay there (`m9sd/PHR.TERM_RESULTS.tsv.gz` md5 d2d797aeacdd6eadb1a22eb5dd781ce5, `m9sd/SD_CTRL.TERM_RESULTS.tsv.gz` md5 89e010f500dbfc6e5529d1536726d73f, `m9sd/SD_PHR.TERM_RESULTS.tsv.gz` md5 0eb351af4a0385c461562275827bbf45, 62,470 rows each).
Committed compact outputs in `/home/guarracino/git/phrs/scripts/ci/`:
`m9_matched_sd_enrichment.comparison.tsv` (500 terms, supported in any target or headline, all three targets side by side), `m9_matched_sd_enrichment.summary.json`, `m9_matched_sd_enrichment.log`, `m9_matched_sd_enrichment.v7_rerun_vs_committed.tsv`.

## Step 1, the V7 PHR rerun

`v7_copy_enrichment.py run` in the staged tree returned status PASS, 18 of 18 checks, 209 primary-supported and 211 overlap-supported terms.
9 of the 10 files in the committed V7 output manifest came out byte-identical (EXACT_TERM_CONTRIBUTORS, MAPPING_COVERAGE, NAMED_COHORT_AUDIT, COMMUNITY_TERM_SUMMARY, V7_VALIDATION.json, FINAL_V7_REPORT.md and the three code and protocol files).
TERM_RESULTS.tsv.gz differs in 12 of 312,350 p and q values, all at floating-point rounding (largest relative difference 5.8e-11, on a BH q of 0.170, all others at or below 3.5e-16), with 0 differences in any count and 0 in any decision.
The rerun used Python 3.11.14, and we did not identify the Python build that wrote the committed table, so we did not test the cause of the last-digit differences. Our wrapper's PHR table is byte-identical (decompressed) to the V7 rerun table, so the wrapper adds no change of its own.
Every number below comes from job 2926764.

## Step 2 and 3, results

### Counts (midpoint, primary rule)

| target | K | supported terms | GO_BP / GO_MF / GO_CC / Reactome | terms with all copies from one family | survive leave-largest-family-out (M9 rule) | nominal / BH after leave-out | survive, family also removed from background |
|---|---|---|---|---|---|---|---|
| PHR | 187 | 209 | 120 / 45 / 37 / 7 | 124 (59%) | 0 | 30 / 2 | 1 |
| SD_CTRL | 430 | 305 | 204 / 58 / 25 / 18 | 137 (45%) | 6 | 93 / 8 | 6 |
| SD_PHR | 187 | 212 | 121 / 45 / 39 / 7 | 123 (58%) | 2 | 30 / 3 | 2 |

Overlap sensitivity: PHR 211 supported (0 survive leave-out), SD_CTRL 279 (4 survive, 8 with background removal), SD_PHR 212 (2).

### PHR terms against matched SDs

| | count |
|---|---|
| PHR-supported terms | 209 |
| also supported in SD_CTRL | 24 |
| PHR-only | 185 |
| PHR terms nominally significant (p <= 0.05) in SD_CTRL | 77 |
| PHR terms passing BH alone in SD_CTRL | 46 |
| PHR terms with 0 term-bearing copies in SD_CTRL | 13 |
| SD_CTRL-supported terms | 305 |
| SD_CTRL-only (absent from PHR support) | 281 |
| SD_CTRL-supported terms with 0 term-bearing PHR copies | 219 |

By the family that dominates each PHR term:

| PHR dominant family | PHR terms | supported in SD_CTRL | nominal in SD_CTRL |
|---|---|---|---|
| DUX4 | 72 | 0 | 33 |
| DDX11 | 49 | 0 | 3 |
| SEPTIN14 | 37 | 21 | 32 |
| WASHC1 | 28 | 2 | 3 |
| WBP1L | 10 | 0 | 0 |
| IL9R | 6 | 0 | 0 |
| CIC | 5 | 1 | 5 |
| RPL23A | 2 | 0 | 0 |

The 33 nominal DUX4-dominated terms in SD_CTRL are broad transcription-factor and cell-cycle terms reached through other families (for example positive regulation of DNA-templated transcription, GO:0045893, 30 of 430 control copies, largest family GTF2I with 9, p = 0.012), not through DUX4.
The 21 shared SEPTIN14 terms are septin, cytokinesis, GTP binding and acrosome terms. In 11 of the 24 shared terms the same family is largest in both sets (SEPTIN14 in 10, CIC in 1). In the other 13 the largest control-SD family is SNX18 (20 control copies, 6 terms) or BMS1 (12 copies, 7 terms).
The 281 SD_CTRL-only terms are dominated by ABCD1 (76 terms), SNX18 (50), CYP4F3 (26), PABPC1 (19) and DRD5 (18), families with 0 copies in PHRs, so the reverse direction gives the same picture: each duplication compartment has its own amplified families.

### Headline terms (midpoint, a / K, fold, exact p, global Holm)

| term | PHR | SD_CTRL (matched SDs) | SD_PHR |
|---|---|---|---|
| Zygotic genome activation, R-HSA-9819196 (direct) | 65/187, 221, 2.3e-118, 7.3e-114, supported, all DUX4 | 4/430, 2.6, 0.070, 1.0, not supported (DUXA 3, other 1) | 66/187, 229, 6.8e-121, supported |
| Maternal to zygotic transition, R-HSA-9816359 (ancestor) | 65/187, 40.8, 2.3e-81, 7.1e-77, supported | 12/430, 2.7, 0.0022, 1.0, not supported (PABPC1 8) | 66/187, 41.5, 3.6e-83, supported |
| negative regulation of G0 to G1 transition, GO:0070317 | 65/187, 789, 2.9e-136, 9.0e-132, supported | 1/430, 0.94, 0.66, 1.0 | 66/187, 863, supported |
| spermatid development, GO:0007286 (direct) | 19/187, 25.4, 2.5e-20, 7.8e-16, supported, all SEPTIN14 | 10/430, 5.4, 3.0e-5, Holm 0.93 (BH q 0.0017), not supported, all SEPTIN14 | 19/187, 25.4, supported |
| spermatid differentiation, GO:0048515 (ancestor) | 19/187, 12.5, 4.5e-15, 1.4e-10, supported | 13/430, 3.6, 1.1e-4, Holm 1.0 (BH q 0.0052), not supported | 19/187, supported |
| neuron migration, GO:0001764 (SEPTIN14) | 19/187, 24.3, 5.5e-20, 1.7e-15, supported | 10/430, 5.2, 4.3e-5, Holm 1.0, not supported | 19/187, supported |
| septin complex, GO:0031105 | 19/187, 65.9, 3.9e-27, 1.2e-22, supported | 11/430, 14.2, 1.8e-9, 5.5e-5, supported | 19/187, supported |
| sensory perception of smell, GO:0007608 (ancestor) | 7/187, 3.6, 0.0037, 1.0, not supported | 7/430, 1.6, 0.17, 1.0 | 7/187, 0.0037, not supported |
| olfactory receptor activity, GO:0004984 | 7/187, 2.6, 0.020, 1.0 | 7/430, 1.1, 0.43, 1.0 | 7/187, 0.020 |
| CXCL12 signaling, GO:0038146 (WBP1L) | 14/187, 397, 1.3e-27, 3.9e-23, supported | 0/430 | 14/187, supported |
| nucleolar chromatin organization, GO:1990700 (DDX11) | 10/187, 850, 2.4e-21, 7.5e-17, supported | 1/430, 6.7, 0.15, 1.0 | 10/187, supported |

After leave-largest-family-out every supported headline term above has p' >= 0.32 in every target (p' = 1.0 for all of them in PHRs, 0.32 to 0.59 for septin complex in SD_CTRL). The comparison table gives p' for each term and target.
The one PHR term that survives the symmetric leave-out is positive regulation of DNA-templated transcription (GO:0045893), 84 of 187 copies, 65 from DUX4, 19 from 3 other families. The 6 SD_CTRL survivors are cellular response to mechanical, external, abiotic and environmental stimulus, actin cytoskeleton (largest family CNN2, 8 copies, 4 to 8 families each) and fatty acid derivative metabolic process (ABCD1, 7 copies, 8 families).

## Conclusion

Against 192 non-subtelomeric SD loci matched to PHR SD pairs on identity, length and copy number (430 annotated gene copies), the paper's V7 test supports 305 terms, and only 24 of the 209 PHR terms are among them (185 PHR-only, 281 SD-only).
The DUX4 zygotic-genome-activation terms (72 of 209 PHR terms, ZGA 65 of 187 PHR copies, p = 2.3e-118) are specific to PHRs among matched duplications: the matched SDs carry 1 DUX4 copy and ZGA reaches 4 of 430 copies (p = 0.070).
The SEPTIN14 terms are partly generic to duplicated sequence: 21 of the 37 SEPTIN14-dominated PHR terms are also supported in matched SDs, which carry 10 SEPTIN14 copies, and spermatid development itself is nominal there (p = 3.0e-5, BH q = 0.0017) but fails global Holm (0.93) against Holm 7.8e-16 in PHRs.
Olfactory terms are significant in neither set.
Collapsing copies to families removes almost everything in both sets (0 of 209 PHR terms and 6 of 305 SD terms survive leave-largest-family-out), so the matched comparison does not show a family-independent functional signal in either compartment.
What differs between PHRs and matched SDs is which families are amplified: DUX4, DDX11, WASHC1, WBP1L, IL9R and RPL23A at chromosome ends, ABCD1, SNX18, CYP4F3, PABPC1 and DRD5 in the matched interstitial and pericentromeric SDs, with SEPTIN14 and CIC in both.
A sentence for the reply could read: "Against matched non-subtelomeric segmental duplications the same test supports 305 terms, of which 24 overlap the 209 PHR terms (21 of them SEPTIN14-driven), while the DUX4/zygotic-genome-activation terms are absent (4 of 430 SD copies, p = 0.07). In both compartments the enrichments depend on single amplified families (0 of 209 and 6 of 305 terms survive removal of the largest family)."

## What we could not do, and limits

1. The matched controls are matched to PHR SD pairs, not to PHR gene content, and they cover 26.9 Mb against 6.0 Mb of PHR, so K differs (430 vs 187). The hypergeometric test accounts for K, but a larger K gives the SD target more power, which makes the absence of DUX4 terms there stronger, not weaker.
2. 189 of 347 PHR SD pairs had no control within the 0.5 SD caliper (the highest identity and copy-number pairs), so the controls represent the lower part of the PHR SD distribution.
3. We did not test PHR against matched SDs directly (a two-target test of copy proportions). That would be a new statistic, outside the V7 protocol, and we did not add it.
4. We did not rerun V6, the source-assignment freeze or the hypothesis freeze. We used the frozen V6 objects as V7 does, verified by sha256 against the V6 audited manifest.
5. The 215 PHR copies and 658 control-SD copies without a defensible ontology source are invisible to both runs, as in `/home/guarracino/git/phrs/response/notes/M9_enrichment_dependence.md` section 3.
6. The V7 rerun is equal to the committed table in all counts and decisions but not byte-for-byte (12 p/q values differ at rounding), so the committed `TERM_RESULTS.tsv.gz` sha256 cannot be reproduced with Python 3.11.14.
