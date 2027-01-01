# Harmonization tracker — remaining items after the paper/letter rewrite

Status as of 2026-12-31, after `fafbd840` (paper + letter rewritten to the reconciled verdict)
and `c8488cf8` (REPORT.md aligned to the covariates-kept marginal). These are the items the
harmonization pass (GLM-5.3, `3d57cd09`) flagged as still inconsistent or stale.

| id | item | state | owner |
|---|---|---|---|
| **I1** | Fig. 3 + Source Data still carry per-arm estimates | **RESOLVED** | Fig 3 worker (deepseek), 2026-12-31 |
| **I2** | Planted-ratio calibration sentences computed under the per-arm pipeline | **RESOLVED** (removed) | text worker (GLM-5.3), 2026-12-31 |
| **I3** | `scripts/ci/audit_groups/contact3d.py` asserts pre-rewrite sentences | **RESOLVED** | text worker (GLM-5.3), 2026-12-31 |
| **I4** | Wording items: "cannot come from a misplaced read"; "only 67 contacts can be ligations"; "Outside this satellite" | **RESOLVED** | text worker (GLM-5.3), 2026-12-31 |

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


## Resolution log (2026-12-31, workflow 6fcaa650)

- **I1 RESOLVED.** Fig 3 / Source Data re-rendered from the marginal (covariates-kept, no per-arm
  effect) values. `ratio.tsv`: four maps 2.811/2.400/2.014; per map marginal (panel b) 2.163/1.943/1.717
  (HG002 Hi-C), 4.472/3.223/2.404 (CHM13 Hi-C), 2.869/2.594/2.276 (PoreC), 4.105/3.222/1.785 (CiFi).
  `near.tsv`: inside the PHR 2.811/2.400/2.014; unambiguous arm (U1) 2.110/1.759/1.527;
  0–100 kb 1.551 (1.023–2.538); 100–600 kb 1.740 (1.134–2.849); 600–1,000 kb 1.484 (0.883–2.452).
  low/high = NA where no interval exists (marginal four-map rows, no-XY rows); the R script skips
  NA bars. Note: the six-genome clean-arm universe excludes the acrocentric short arms, so
  `left_out=0` and `left_out=1` rows are equal (a known property of the clean-arm set); `noXY`
  (left_out=2) additionally drops chrX_q/chrY_q. `make_source_data_fig3.py` and
  `make_fig3_contacts.R` updated and re-run; Source_Data_Fig3.xlsx refreshed (3 sheets, 8/15/15 rows).
  U3 (1.613/1.209/0.900) verified but not plotted: the caption/Results only show U0 and U1 rows.
- **I2 RESOLVED — deleted.** Planted-ratio calibration sentences (per-arm pipeline) removed from
  paper.tex Methods and RESPONSE_LETTER.md (major point 3); the dangling tolerance fragment removed too.
- **I3 RESOLVED.** `scripts/ci/audit_groups/contact3d.py`: 19 assertions removed (content deleted),
  25 updated to the rewritten text, 9 marginal numbers asserted; 153/153 text checks + 12 properties ok.
- **I4 RESOLVED.** paper.tex:1131 -> "Each mate fits its own place at least three edits better than
  every other chromosome, so we used no simulated contacts here."; paper.tex:333 -> "Over four stages
  of meiotic prophase 67 contacts met the combined placement, satellite and cut-distance criteria;
  35 had the same direction, too few for a reliable arm-level test."; letter:418 -> "Among the pairs
  that are not both on this satellite, 67 contacts…".
- Build after all edits: exit 0, 0 undefined, 73 pages.
- Pre-existing audit failures outside I1–I4 (flank_bridge punctuation drift; ED3 panel-letter
  exemption gap; survey needs untracked Source_Data_Fig2.xlsx) remain.
