# PHR contact analysis — independent scientific reconciliation

**Branch:** `contact-reconciliation`, based on `origin/main` = `491358b8` (2026-12-30).
**Authorised by:** Erik Garrison (operator directive, 2026-12-30).
**Status:** agenda committed before any analysis. Nothing in `submission/` is to be edited;
no correspondence sent; no private data released, until the operator reviews the report.

---

## 0. Model identities (resolved against the installed configuration)

| role | provider / model id | thinking | where resolved |
|---|---|---|---|
| parent / orchestrator | `lunaroute` / `deepseek-4.1-flash` | max | `PI_PROVIDER`, `PI_MODEL`, `PI_REASONING_LEVEL` |
| **dialectician** | `openai-codex` / `gpt-6.3-astra` | max | `~/.pi/agent/pi-dialectic-settings.json` |
| **all substantive workers, incl. independent verification** | `lunaroute` / `deepseek-4.1-flash` | max | `~/.pi/agent/settings.json` → `subagents.{defaultProvider,defaultModel,defaultThinking}` |

No Anthropic models are used. Any change of model is recorded in `LEDGER.md` and is not silent.

## 1. Scientific objective

How much does PHR sequence similarity predict physical proximity between chromosome ends,
independently of artifacts that sequence similarity itself creates?

The biological hypothesis (similarity promotes interaction) makes the measurement hard: the
feature hypothesized to cause the contact also makes reads hard to place. A filter can remove
artifacts, genuine signal, or both. Neither the original positive association nor the revised
weaker association is accepted as ground truth. We reconstruct the transition from the
original analysis to the revised analysis **one methodological change at a time** and ask what
the data distinguish, at their actual resolution.

Do not optimise for vindicating or rejecting either interpretation.

## 2. Starting point (all present in git; sha = commit)

| object | where | checkpoint |
|---|---|---|
| original flank Mantel (inter-chromosomal arm pairs) | `scripts/hic/bw_mantel_pairsets.tsv` at `fcee68cb` | HG002 ρ≈0.524, CHM13 ρ≈0.533 |
| 2026-12-26 read-level revision | `d91b3ee7` | mouse orientation + restriction-fragment diagnostics |
| 2026-12-30 flank bridge | `1e3fe3ac` + `data/audit_sources/flank_bridge/` | exact 100 kb windows, clean arms: ρ≈0.160 (HG002), 0.101 (CHM13); at margin 3: 0.143 / 0.110 |
| current head | `491358b8` | — |
| mouse satellite masking | `scripts/mouse/satmask/` | matched-arm-pair comparison, 318 pairs, 20 kb, ≈0.80 after masking |
| reviewer requests, protocols, provenance | `response/PEER_REVIEW.md`, `response/RESPONSE_LETTER.md`, `scripts/`, `data/audit_sources/` | — |
| numbers behind the paper | `data/audit_sources/{contact,contact3d,contact_methods,homology,...}` | MANIFEST.tsv with moosefs origin + md5 |
| raw outputs | `/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/` and siblings | reachable |

The December 30 bridge is **important new work, not an analysis to discard**. Verify its
coordinate correction, arm exclusions and filter implementation independently.

## 3. Lanes (independent workers; explicit hypotheses; adversarial verification)

### A — Reconcile the human flank analysis
Reconstruct the original matrices and original statistic exactly (same arm-pair universe,
similarity measure, normalisation, sample; zeros included and their published handling
reproduced separately). Build a sequential bridge, one change at a time:
1. original overlapping 50 kb bins;
2. exact adjacent 0–100 kb intervals, both mates inside;
3. exclude/stratify sequence still overlapping PHRs in extended calls; report clean arms
   (no acrocentric, no sex) separately;
4. MAPQ ≥ 2; own-placement edit limit; overlap/duplicate filters; alternative-placement edit
   margins 0, 1, 2, 3, 9 — separately and cumulatively.

Repeat at finer resolutions / additional flank distances. Record why every contact
disappears. Quantify PHR-side vs genuinely-outside-PHR sequence, haplotype/reference
differences, per-arm influence. Start HG002 + CHM13; extend to other genomes once validated.

### B — Separate loss of information from removal of artifacts
For every filter, draw repeated random subsets of the pre-filter contact universe at the same
retained count (preserving molecular sampling units, weights, sample structure) and re-run the
original analysis; compare actual filtered effects with the thinning distribution. Report
retention by similarity, arm, mappability, sequence composition. Quantify what happens to
effect magnitude, uncertainty, empty pairs and coverage **independently**. A loss of
significance after loss of information is not a disappearance of the association.
Evaluate whether MAPQ and edit margin capture different information; test calibrated placement
probabilities / weighted contacts as accuracy–retention tradeoffs; do not assume one edit gap
across technologies.

### C — Calibrate artifact and genuine-contact models
Reproduce the contact-free and planted-contact simulations; check they jointly reproduce real
read lengths, errors, base qualities, edit distributions, alternative placements, repeat
composition, restriction-fragment properties, absolute contact counts by arm pair. Test
whether contact-free simulations reproduce the **clean-flank** signal and its filter response,
not just the original overlapping-bin correlation. Resolve `real` vs `real_def`.
Verify the planted-contact table: denominators, missing alternative placements, and whether
the calibration transfers from planted PHR contacts to the flank data. Compare artifact-only,
genuine-association, mixed models under identical observation and filtering. An artifact model
must explain the quantitative signal, not just show an artifact could exist; a residual is not
genuine until its uncertainty and plausible artifact contribution are characterised.

### D — Reconcile statistical interpretations
Run original Mantel/Spearman and B/W and the revised count-based models on **exactly the same
matrices**. Continuous similarity and categorical thresholds; with/without arm effects,
exposure offsets, covariates. Explain what each statistic estimates; whether conditioning
removes a confounder or conditions away part of the hypothesis. Arm/chromosome-aware
resampling and permutation; leverage of individual arms. Matched non-subtelomeric duplications
under the same pipeline, accounting for limited overlap. No p=0.05 decision rule: effect sizes,
uncertainty, sample sizes, practical identifiability.

### E — Independently recover the mouse result
Reproduce the four-stage mouse analysis including matched-arm satellite masking (same 318
retained arm pairs at 20 kb; masking strengthens to ≈0.80; nearly satellite-free q–q subset
also positive). Reconcile with the later observation (5.05M of 6.27M nominal interchromosomal
PHR read pairs have both mates on minor satellite; 99.89% opposite repeat-unit orientation).
Verify enzyme, library prep, reference completeness, strain, mapping alternatives, actual
orientation distributions. Use the original arm-pair matrix; compare separately and jointly:
satellite masking of contact bins vs masking before PHR calling; q–q / p–p / mixed; same- vs
opposite-strand diagnostics; restriction-site distance (rationale for the 1 kb cutoff);
placement confidence, duplicates, overlap. Measure orientation/cut-site diagnostics within
the same subsets that produced the earlier positive associations. Calibrate genuine-ligation
vs uncut-fragment expectations from the library itself. Does the artifact explanation account
for the previously stronger association **outside** satellite-rich regions?

## 4. Dialectic protocol

Each lane: independent worker → explicit hypothesis → analysis → **adversarial verification
by a different worker who reproduces the key comparisons from the data**, not from prose.
Contrary results are preserved. The dialectician (`openai-codex/gpt-6.3-astra`, max) reviews
each stage's products and asks: *what additional observation would actually distinguish the
competing explanations?* — then those observations are pursued, rather than inventing
increasingly restrictive hypothetical objections. Evidentiary standards are the same for the
biological mechanism and the artifact explanation. No demand for impossible precision,
exhaustive sequence-context modelling, or a predetermined significance level.

## 5. Ledger and reproducibility

- `LEDGER.md` — chronological decision ledger: date, decision, evidence, who (parent / worker
  id / dialectician), what alternative was rejected and why.
- `PROVENANCE.md` — data provenance and exact commands.
- `scripts/` — versioned scripts; deterministic seeds; machine-readable tables under
  `tables/`; figures under `figures/`.
- Resource usage recorded; prefer reuse of existing data/scripts/alignments/intermediates
  before expensive new computation.

## 6. Deliverable (completion criterion)

Standalone `reconciliation/REPORT.md` with:
- a **single stepwise figure** for each of the human and mouse analyses;
- exact tables;
- what is established vs uncertain;
- proposed manuscript / response-letter language proportionate to the findings;
- a statement of which competing models remain distinguishable and which do not (if
  underpowered).

Completion means: we can explain the observed changes and state what the available data
support, at their actual resolution. A positive, null, mixed or unresolved conclusion is
acceptable if quantitatively justified. The broader PHR evolutionary findings are preserved;
the independently refuted pedigree events are not reopened.
