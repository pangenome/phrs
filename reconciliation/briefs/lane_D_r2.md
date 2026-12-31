# Lane D — round 2: does similarity predict beyond arm propensity and placement selection?

Read `reconciliation/lanes/D/report.md`, `reconciliation/dialectician_round1.md`, then do this.
Write `reconciliation/lanes/D/report_r2.md`.

## The dialectician's order (verbatim)
**D — Does similarity predict beyond arm propensity and placement selection?** Correct eligible
arms and kinds, group cross-validation by biological arm pair across genomes, and report
arm/chromosome-resampled contrasts. Fit a distance interaction on A's common rows. Independently
rebuild the four-map PHR fit from `certain/review/fin3/tab_genome/` and
`scripts/hic/contact_certain_ratio.py`, including nested uniqueness filters, molecule weights and
simulated reassignment. Compare observed attenuation with C's planted positive and neutral models.
Report both marginal and conditional estimates; neither automatically identifies causation.

## Corrections (dialectician)
- your degree–top-partner correlations 0.619/0.639 and degree–summed-similarity 0.680/0.679
  included arms with zero degree/exposure; on the 33 nonmissing-effect rows the values are
  ≈0.301/0.342 and 0.390/0.388. The fitted-effect vs degree ~0.90 remains supported.
- `six_genome_poisson.py:96-118` constructs U before genome-specific exclusions;
  `leverage_and_resampling.py:220-269` bootstraps 41 not 33 eligible labels and derives
  permutation kinds from CHM13 metadata only (chr6p and excluded Y arms have missing kinds).
  Recompute uncertainty on the actual eligible universe.
- random half-row cross-fitting permits the same biological arm pair in train and test across
  genomes; its 100 split quantiles are not confidence intervals.
- the distance-class check is invariant by construction; test a similarity-by-distance interaction.
- matched-SD result is genuinely unresolved (70/177 Hi-C, 183 Pore-C matched groups; paired
  intervals crossing zero; no read-level filter ladder) — do not call it a negative specificity test.

## Deliverable
`reconciliation/lanes/D/report_r2.md` + r2_* tables/scripts; commands.log. End with
**What this establishes**, **What remains uncertain**.
