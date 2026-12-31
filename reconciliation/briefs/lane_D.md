# Lane D — Reconcile statistical interpretations

Read `reconciliation/briefs/COMMON.md` first.

## Goal
Run the original statistics (Mantel/Spearman, B/W) and the revised count-based models on exactly
the same matrices, and determine what each statistic estimates — and whether the covariates
condition away a confounder or part of the hypothesised process.

## Steps
1. **Same matrix, different statistics**:
   - original Mantel/Spearman (arm-pair rank correlation of similarity and contact);
   - B/W (between/within community contrast);
   - revised Poisson density model (one effect per arm, covariates: arm type, chromosome size,
     A/B compartment, Alu/L1, distance classes, similarity class) — `scripts/hic/contact_certain_ratio.py`,
     `contact_controls_r3m3.py`, `data/audit_sources/contact3d/`;
   - continuous similarity vs categorical classes (most-similar quarter / third quarter / lower half),
     at the same arm-pair set.
   Apply them to the original 50 kb bins, the exact 100 kb windows, clean arms, filtered sets.
2. **Arm effects and covariates.** Explain what the per-arm effect absorbs (contact propensity).
   Test with and without arm effects, exposure offsets (arm length / number of pairs) and
   covariates. Is conditioning on arm contact propensity a confounder control or conditioning
   away the signal (since similarity is between-arm clustered)?
3. **Resampling and leverage.** Arm/chromosome-aware resampling or permutation (arm resampling,
   permutation of similarities within arm kinds); leave-one-arm-out; leverage by individual arms.
4. **Matched non-subtelomeric duplications** under the same measurement pipeline; account for
   limited overlap in matched populations (how many PHR pairs found controls).
5. **Reporting rules**: no p=0.05 decision rule. Report effect sizes, uncertainty, sample sizes,
   practical identifiability. State what each statistic estimates and what the numbers imply
   about the association.

## Deliverables (in `reconciliation/lanes/D/`)
- `report.md`, tables (`tables/statistics_matrix.tsv`), scripts, commands.log.
