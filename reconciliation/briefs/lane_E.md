# Lane E — Independently recover the mouse result

Read `reconciliation/briefs/COMMON.md` first.

## Goal
Reproduce the original four-stage mouse contact analysis, including the matched-arm satellite-masking
experiments, then reconcile it with the later "uncut fragment" orientation diagnostics.

## Background
- Original: `scripts/mouse/satmask/` (mantel_all_summary.tsv, mantel_unmasked_on_satpairs.tsv,
  mantel_arm_permutation.py, sharing_pair_ranks.tsv, seqlevel_masked.py, exact_sparse.py,
  rm_to_mask.py, ...). On the same 318 retained arm pairs at 20 kb resolution, masking strengthened
  correlations across all four stages (≈0.80 after masking); the nearly satellite-free q–q subset
  also retained positive associations.
- Later (Dec 26 commit d91b3ee7): about 5.05 million of 6.27 million nominal interchromosomal PHR
  read pairs have both mates on minor satellite, and 99.89% of those have opposite repeat-unit
  orientations. This is evidence of a possible uncut-fragment artifact.
- Data on moosefs: `/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/` (satmask_armperm, b6remap,
  commonmask, subtelo_1Mb, similarity_1Mb, ...); repo `data/audit_sources/mouse_discussion/`,
  `scripts/mouse/`.

## Steps
1. Reproduce the four-stage analysis and the masked/unmasked comparison (318 arm pairs, 20 kb).
   Verify the numbers: unmasked stage rho values (leptotene..diplotene), masked ≈0.80.
2. Verify the library: enzyme (which restriction enzyme), library preparation, reference
   completeness (T2T B6/CAST), strain, mapping alternatives, read lengths; the actual
   orientation distributions (same/opposite repeat-unit direction) per stage and per subset.
3. Using the original arm-pair matrix compare, separately then jointly:
   - satellite masking of *contact bins* vs masking *before PHR calling*;
   - q–q, p–p, mixed arm pairs (and q–q nearly satellite-free subset);
   - same/opposite strand diagnostic categories;
   - restriction-site distance (and the rationale for the 1 kb cutoff);
   - placement confidence, duplicates, overlap handling.
4. Measure the orientation/cut-site diagnostics **within the same subsets that produced the
   earlier positive associations** (not only in the overall raw contacts).
5. Calibrate genuine-ligation vs uncut-fragment expectations from the library itself.
   Ask: does the revised artifact explanation account for the previously stronger association
   *outside* satellite-rich regions, not merely the large raw count of ambiguous satellite contacts?

## Deliverables (in `reconciliation/lanes/E/`)
- `report.md`, tables (`tables/mouse_stage_reconciliation.tsv`), scripts, commands.log.
