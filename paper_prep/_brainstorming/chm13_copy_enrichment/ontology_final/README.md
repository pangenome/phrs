# V7 copy-number-aware ontology enrichment on the final PHR set

We reran the paper's CHM13 V7 physical-copy ontology enrichment, unchanged, with PHR membership taken from the final PHR BED `/home/guarracino/git/phrs/data/chm13.phrs.final.bed` (38 intervals) instead of the 37-interval BED of the frozen V6/V7 release.

Driver: `/home/guarracino/git/phrs/scripts/ci/ontology_final_phr.sbatch` (job 2973591, 2026-12-08), running `/home/guarracino/git/phrs/scripts/ci/ontology_final_phr.py` and then `/home/guarracino/git/phrs/scripts/ci/m9_matched_sd_enrichment.py` with `M9_PHR_FROZEN=0` and the final matched-SD pairs `/home/guarracino/git/phrs/paper_prep/_brainstorming/matched_sd_control/final33/chm13_msd_cen_c0.25.pairs.tsv`.
Full outputs: `octopus01:/moosefs/guarracino/HPRCv2/PHR_III/matched_sd/ontology_final/out.2973591/` (sha256 of the files over 1 MB in `LARGE_OUTPUTS_ON_MOOSEFS.sha256`).

Regression: with the 37-interval BED the recomputed membership equals the frozen columns (0 of 61,312 copies differ) and the rebuilt V6 contributor ledger equals the V6 release ledger (17,579 rows, 0 differ).
The community attribution (`build_community_attribution.py`) and the ED2 heatmap (`make_functional_component_heatmap.R`) reproduce the committed V7 outputs byte for byte (heatmap PNG pixel-identical) on the frozen inputs.

Final set: the PHR copies by midpoint go from 402 to 404 and the ontology-eligible ones from 187 to 189 (gained RPL23AP53 on 8p and SCGB1C2 on 17p, none lost).
Supported terms go from 209 to 211 (gained GO:0048609 and GO:0003006, both ancestors with 32 copies, largest family SEPTIN14), none lost.
V7 validation 18 of 18 PASS after re-evaluating the two checks pinned to the frozen ledger (its sha256 and its 17,579 rows) on the final ledger (17,625 rows).
ED2 changes in one cell (RPL23A class on 8p, 0 to 1 copy).

Matched-SD control on the final set: 155 loci (84 interstitial, 71 pericentromeric, 25,412,492 bp), K = 404 copies from 146 families, 288 supported terms, 21 of the 211 PHR terms shared (19 SEPTIN14, 2 WASHC1).
After leave-largest-family-out 0 of 211 PHR terms and 4 of 288 control terms survive.
The 53 SD loci overlapping PHRs recover 210 of the 211 PHR terms among their 212.
Zygotic genome activation in the control: 4 copies (3 DUXA, 1 DUX4).
DUX4 copy threshold (`/home/guarracino/git/phrs/scripts/ci/zga_dux4_copy_threshold.final.txt`): still 6 copies (fold 29.3, Holm 0.0035), fails at 5 (Holm 0.092).

Files here: `SUMMARY.json`, `V7_VALIDATION.json`, `MAPPING_COVERAGE.tsv`, `NAMED_COHORT_AUDIT.tsv` and `v7final.log`, with the M9 summary, comparison table and log in `m9/` and compact tables in `community_attribution/` and `heatmap/`.
