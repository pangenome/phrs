# Lane C — Calibrate artifact and genuine-contact models

Read `reconciliation/briefs/COMMON.md` first.

## Goal
Test the artifact (contact-free) and genuine-contact (planted) simulation models against the real
data, decide what they can and cannot explain, and whether they account for the *clean-flank*
signal, not only the original overlapping-bin correlation.

## Steps
1. **Reproduce the contact-free simulations.** Source: `scripts/hic/sim_hic_null.py`,
   `sim_porec_null.py`, `sim_hic_placement.py`, `misplaced_reads_similarity.py`,
   `/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/` (simhic, corrected, ctl, twin, ...),
   `data/audit_sources/contact3d/`. Check: do they reproduce real read lengths, base qualities,
   errors, alignment-edit distributions, alternative placements, repeat composition,
   restriction-fragment properties, absolute contact counts by arm pair.
2. **Clean-flank signal**: do contact-free simulations reproduce the signal on the *exact*
   0–100 kb flanks (0.101 CHM13, 0.160 HG002) and its response to the same filters (MAPQ,
   edit margin, clean arms), not only the original overlapping-bin correlation (0.52–0.54)?
   Resolve the difference between `real` and `real_def` controls
   (`flank_bridge/step2/HG002.real`, `HG002.real_def`, ...; `step2_mantel_inter.tsv`).
   Read `flank_bridge/docs/FINDINGS.md` and `FINAL_TABLE.md` and verify their claims.
3. **Planted contacts**: reproduce the planted-contact table. Verify its denominator (how many
   planted contacts), the treatment of missing alternative placements, and whether the
   calibration (at margins 1–2 accuracy high but large loss of correct contacts) transfers from
   planted PHR contacts to the actual flank data. Positive controls must show what realistic
   biological signals survive the pipeline.
4. **Model comparison**: artifact-only vs genuine-association vs mixed models under identical
   observation and filtering procedures. Where possible estimate the mixture empirically (e.g. from
   the distribution of edit margins/directions). An artifact model must explain the quantitative
   signal, not merely demonstrate that an artifact could exist; a positive residual must be
   characterised with its uncertainty and plausible artifact contribution.

## Deliverables (in `reconciliation/lanes/C/`)
- `report.md`, tables, scripts, commands.log. State what the simulations reproduce and what they
  do not; which model explains the clean-flank signal and the original signal.
