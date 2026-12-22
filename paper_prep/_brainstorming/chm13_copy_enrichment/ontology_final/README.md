# V7 copy-number-aware ontology enrichment on the final PHR set, one copy per stretch of DNA

We test every GO and Reactome term for an excess of CHM13 gene copies in PHRs, with PHR membership from `/home/guarracino/git/phrs/data/chm13.phrs.final.bed` (38 intervals).

One copy per stretch of DNA: the RefSeq/Liftoff annotation places some genes twice on the same DNA, for example SEPTIN14P11 and SEPTIN14P22 on opposite strands of chr11:145,023-147,605.
Two records that take their terms from the same gene and overlap by at least half of the shorter one count once, and we keep the longer one (`/home/guarracino/git/phrs/scripts/ci/one_copy_per_locus.py`).
This drops 73 of 61,312 records (16 in PHRs: 9 SEPTIN14 and 7 WBP1L), each with the terms of the kept record. `v7final.log` lists them.
With other thresholds the rule drops 85 records at any overlap, 74 records at 0.25, 72 records at 0.75, 72 records at 0.9, 69 records at 0.99, and 16 of them in PHRs at every threshold.
A rule on overlap alone would merge different genes that share exons (PCDHA, PCDHG and UGT1A clusters).

Driver: `/home/guarracino/git/phrs/scripts/ci/ontology_final_phr.sbatch` (job 2997034, 2026-12-22), running `/home/guarracino/git/phrs/scripts/ci/ontology_final_phr.py` and then `/home/guarracino/git/phrs/scripts/ci/m9_matched_sd_enrichment.py` with `M9_PHR_FROZEN=0` and the final matched-SD pairs `/home/guarracino/git/phrs/paper_prep/_brainstorming/matched_sd_control/final33/chm13_msd_cen_c0.25.pairs.tsv`.
Full outputs: `octopus01:/moosefs/guarracino/HPRCv2/PHR_III/matched_sd/ontology_final/out.2997034/` (sha256 of the files over 1 MB in `LARGE_OUTPUTS_ON_MOOSEFS.sha256`).

Regression, before the one-copy step: with the 37-interval BED the recomputed membership equals the frozen columns (0 of 61,312 copies differ) and the rebuilt V6 contributor ledger equals the V6 release ledger (17,579 rows, 0 differ).
A separate program that reads the source map and the term edges gives the same N, K, families, supported terms, leave-out and control counts.

Result: 388 copies with the midpoint in a PHR, 173 with a term, universe 31,893, 189 supported terms, 117 of them from a single family.
After leave-largest-family-out 1 of 189 terms survives (GO:0045893, led by DUX4), with and without removing the family from the background.
V7 validation 18 of 18 PASS after re-evaluating the check pinned to the frozen ledger on the final ledger (16,510 rows).

Matched-SD control: 155 loci (84 interstitial, 71 pericentromeric, 25,412,492 bp), K = 397 copies from 146 families, 284 supported terms, 4 of the 189 PHR terms shared (WASHC1 2 and SEPTIN14 2 in PHRs, SNX18 in the control).
The 53 SD loci overlapping PHRs recover the 189 PHR terms among their 192.
Zygotic genome activation in the control: 4 copies (3 DUXA, 1 DUX4).
DUX4 copy threshold (`/home/guarracino/git/phrs/scripts/ci/zga_dux4_copy_threshold.final.txt`): 5 copies (fold 28.1, Holm 0.049), fails at 4.
Families counted once (job 2997035, `/home/guarracino/git/phrs/scripts/ci/m9_family_collapsed.log`): none of the 189 terms.

Extended Data Fig. 2: `/home/guarracino/git/phrs/scripts/community_rerun/ed2_partition.sh` with the 754-seed partition, tables in `community_attribution/` and `heatmap/`. With the previous counts it reproduces the previous figure (0 pixels differ at 600 dpi).

Files here: `SUMMARY.json`, `V7_VALIDATION.json`, `MAPPING_COVERAGE.tsv`, `NAMED_COHORT_AUDIT.tsv` and `v7final.log`, with the M9 summary, comparison table and log in `m9/`.
