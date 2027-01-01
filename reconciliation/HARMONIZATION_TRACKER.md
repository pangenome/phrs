# Harmonization tracker — remaining items after the paper/letter rewrite

Status as of 2026-12-31, after `fafbd840` (paper + letter rewritten to the reconciled verdict)
and `c8488cf8` (REPORT.md aligned to the covariates-kept marginal). These are the items the
harmonization pass (GLM-5.3, `3d57cd09`) flagged as still inconsistent or stale.

| id | item | state | owner |
|---|---|---|---|
| **I1** | Fig. 3 + Source Data still carry per-arm estimates | **in progress** | Fig 3 worker (deepseek, workflow 6fcaa650) |
| **I2** | Planted-ratio calibration sentences computed under the per-arm pipeline | **in progress** | text worker (GLM-5.3, workflow 6fcaa650) |
| **I3** | `scripts/ci/audit_groups/contact3d.py` asserts pre-rewrite sentences | **in progress** | text worker (GLM-5.3, workflow 6fcaa650) |
| **I4** | Wording items: "cannot come from a misplaced read"; "only 67 contacts can be ligations"; "Outside this satellite" | **in progress** | text worker (GLM-5.3, workflow 6fcaa650) |

## I1 — Fig. 3 and Source Data

`data/final33/fig3_contacts/{ratio,near}.tsv` (hence `submission/fig/MainFigures/Fig3_contacts.{pdf,png}`
and `submission/source_data/Source_Data_Fig3.xlsx`) still hold the **per-arm** ratios (four maps
2.96/1.99/1.51 with jackknife bars; unambiguous 1.76/1.22/0.97; six-genome 1.11/1.13/1.08) and
disagree with the rewritten text. Must be re-rendered from the **marginal (covariates kept, no
per-arm effect)** numbers:

- four-map ratio (all / no acro-p / no X/Y): 2.811 / 2.400 / 2.014 (U0), 2.110 / 1.759 / 1.527
  (per-mate margin ≥1), 1.613 / 1.209 / 0.900 (margin ≥3) — **point estimates only** (no
  resampling interval exists for the marginal four-map ratios).
- six-genome flank: 1.551 (0–100 kb; arm bootstrap 1.023–2.538, chr 0.972–2.689), 1.740 (100–600;
  1.134–2.849, 1.032–2.998), 1.484 (600–1000; 0.883–2.467).
- **No per-map marginal estimates exist** for Fig 3b — a `contact_certain_ratio`-style fit without
  arm effects must be run per map, or the per-map points dropped.
- The Fig 3 legend has already been rewritten to say: "Bars, 95% intervals (a, 1.96 standard
  errors; the six-genome points of c, a bootstrap over the arms); the points of b and the other
  points of c are point estimates of the fitted model (Methods)." The re-rendered figure must
  match this caption.

## I2 — Planted-ratio calibration provenance

`submission/paper.tex` (Methods, "Density of contacts between similar arms"): the sentence
starting "On maps that we drew from the simulated contacts with a ratio of 1, 1.5, 2 and 3 … the
median estimates were 1.04, 1.56, 2.08 and 3.09 …" and the following "With a standard deviation of
0.5 … 1.23 … 1.77" sentence. `response/RESPONSE_LETTER.md` (Referee #1 major point 3) the
"within 4.3% of the truth … 13.3% above it" sentence and "… 1.23 … 1.77". These were computed
under the per-arm pipeline (`known` draws use the arm effects), so they do not calibrate the
marginal estimator now reported. Recompute under the marginal model or remove.

## I3 — audit script

`scripts/ci/audit_groups/contact3d.py` asserts the old sentences ("median ratio is {permmed0}",
"1.65 to 5.31", "3.0 times", etc.). Update to the rewritten text or remove the stale asserts.

## I4 — wording items (dialectician round 2 cautions)

- `submission/paper.tex:1133` "Such a contact cannot come from a misplaced read, so we used no
  simulated contacts here." → describe the placement criterion instead.
- `submission/paper.tex:333` "Over four stages of meiotic prophase only 67 contacts can be
  ligations that no single chromosome explains, too few for a test." → "67 contacts met the
  combined placement, satellite and cut-distance criteria; 35 had the same direction, too few for
  a reliable arm-level test."
- `response/RESPONSE_LETTER.md` "Outside this satellite 67 contacts …" — "not both on minor
  satellite" is not "outside this satellite"; reword.
