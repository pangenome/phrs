# Decision ledger — PHR contact reconciliation

Chronological. Each entry: date · decision · evidence · who · alternatives rejected.

## 2026-12-30 · L0 · Start
- **Decision:** accept the operator directive; branch `contact-reconciliation` off
  `origin/main` `491358b8`; commit this agenda before any analysis; no edits to
  `submission/`, no correspondence, no data release until operator review.
- **Model identities resolved:** dialectician `openai-codex/gpt-6.3-astra` (thinking max,
  from `~/.pi/agent/pi-dialectic-settings.json`); workers + verification
  `lunaroute/deepseek-4.1-flash` (thinking max, from `~/.pi/agent/settings.json`
  subagents defaults); parent `lunaroute/deepseek-4.1-flash` max. No Anthropic.
- **Starting point recorded** (see AGENDA §2): `fcee68cb` (original flank Mantel
  0.524/0.533), `d91b3ee7` (Dec 26 read-level revision), `1e3fe3ac` + `flank_bridge`
  (Dec 30 flank bridge: 0.160 HG002 / 0.101 CHM13, clean arms), `491358b8` head,
  `scripts/mouse/satmask/` (Dec 18 mouse satellite masking).
- **Alternative rejected:** treating the current revised text as the ground truth and
  defending it. Both the original and revised claims are hypotheses to be tested.

## 2026-12-30 · L1 · Lanes launched
- **Decision:** briefs for lanes A–E written to `reconciliation/briefs/` and committed;
  five read-only workers launched in parallel on `lunaroute/deepseek-4.1-flash:max`
  (workflow `81c6a063-f814-4f0b-82ee-145d3ef10dba`), each confined to `reconciliation/lanes/<X>/`.
  Dialectician review (`openai-codex/gpt-6.3-astra:max`) to follow on their reports.
- **First independent check (parent, read of committed tables):** clean-arm exact-window
  checkpoints reproduce in `data/audit_sources/flank_bridge/series2_*_a3.tsv`:
  HG002 `ex_all` 0.1599 (517 pairs), `ex_margin3` 0.1433; CHM13 `ex_all` 0.1005 (486),
  `ex_margin3` 0.1101. Original `pub_bins_all` on the same table: 0.412 (HG002), 0.484 (CHM13)
  — note these are the clean-arm restricted published-bin values, not the 0.524/0.533 all-arm gate.
  MAPQ>=2 collapses HG002 to 0.031 with 493 of 517 pairs empty (retains ~1/16 of contacts).
- **Alternative rejected:** trusting the summary tables without recomputation (the check above
  is only a consistency check, not independent reproduction; workers must redo from source).

## 2026-12-30 · L2 · Parent intervention on Lane A
- Lane A worker ran `find / -maxdepth 4 -name '*fb*series*'` (scans moosefs, never returns).
  Parent killed the `find` process (pid 76576) and steered the worker: no recursive scans of `/`
  or /moosefs; use targeted paths (`flank_bridge/{scripts,tables,docs,data_fb,step2,...}`,
  `simhic_final33/{certain,ctl,realdist,twin}`, repo `data/audit_sources/flank_bridge/`).
  Worker resumed (13 turns, bash returned). No other worker had a long-running `find`/`grep -r`.

## 2026-12-31 · L3 · Parent intervention on Lane E
- Lane E worker ran `wc -l` over b6remap hicpro parts validPairs: each file 16 GB, 24 files
  (~400 GB on moosefs) — would take hours. Parent killed the loop (pids 247771/252174/252175)
  and steered the worker to HiC-Pro's own stats files:
  `mouse_T2T/b6remap/hicpro/merged/<stage>/stats/<stage>_allValidPairs.mergestat`
  (valid_interaction, valid_interaction_rmdup, trans_interaction, cis_interaction;
  e.g. leptotene_rep1 554,727,909 valid, 382,782,273 after rmdup).
- Lane B's long bash (02_thinning.py) was inspected and left running: legitimate computation,
  96/116 step lines done at 100% CPU, log growing.

## 2026-12-31 · L4 · Second parent intervention on Lane E
- Lane E again ran a recursive scan: `grep -rn "GSE155638|SRR12376885|Zuo"
  /moosefs/guarracino/HPRCv2/data/mouse_T2T/` (tree with 2.7 GB + 3.0 GB fasta and fastq).
  Parent killed it (pids 259760/259761) and repeated the hard rule: no recursive
  grep/find/du/glob over /moosefs; address explicit files or use repo manifests.
  Lane E has tables (mantel_reproduction.tsv, mantel_unmasked_on_satpairs.tsv,
  mantel_arm_permutation.tsv) but no report.md yet. Other lanes also still without report.md.

## 2026-12-31 · L5 · Lanes complete; dialectician round 1 launched
- All five lane workers completed; reports, tables, scripts committed (`37d4ff06`).
  Headline numbers from the five reports:
  - A: original flank Mantel reproduced exactly (0.5330 CHM13 / 0.5243 HG002 at 50 kb);
    published 50 kb bins put 73.8% / 37.7% of weight on PHR-side overhang; exact 100 kb window
    all arms 0.202 / 0.342; clean arms 0.101 / 0.160; clean+margin3 0.110 / 0.143;
    MAPQ>=2 is the dominant filter (82.5% / 97.0% pairs lost) -> clean rho 0.099 / 0.031;
    six-genome clean margin3 mean 0.176 (0-100 kb) / 0.199 (100-600 kb), positive in all six.
  - B: the drop is NOT explained by random thinning (z -11.1/-8.4 exact window; -3.3/-4.0 clean arms);
    but on clean arms the read-level filters change rho no more than random thinning, except
    CHM13 margins slightly above; retention concentrates in the similarity classes removed.
  - C: `real_def` is the valid control (0.524/0.533), `real` a discarded 500 kb attempt;
    contact-free simulations reproduce the published-bin rho because the bins contain PHR
    sequence (they give 0.13-0.18/0.13-0.16 on the exact clean-flank window); they underproduce
    clean-arm contacts 2.5x/11.3x; the HG002 "excess" shrinks to ~0.6 thinning SD when counts
    matched; planted-contact table reproduced but its denominator is the searched subset and
    its cost does not transfer to the (easier-to-place) flank contacts.
  - D: on the same matrix Mantel, B/W and Poisson estimate different things; per-arm effects
    absorb node contact propensity (rho ~0.90) and arm degree correlates with similarity
    exposure (0.62-0.68); cross-fitted held-out Poisson ratios shrink to 1.05-1.09 (six
    genomes) / ~0.95 (CHM13), while the original 50 kb association survives cross-fitting
    (15-29x); matched-SD overlap is limited (100/357, 215/734).
  - E: four-stage Mantel and satellite masking reproduce exactly; 5,045,957/6,272,911 (80.4%)
    contacts both on minor satellite, 99.892% opposite repeat-unit; MAPQ>=20 leaves almost
    nothing; outside satellite 96-99% opposite; same-direction ligation-like subset tiny
    (2,712 certain, 178 outside satellite); haploid contact-free simulations reproduce ~0.80.
- **Dialectician round 1** launched (`openai-codex/gpt-6.3-astra:max`, run c440410c) on the
  five lane reports; brief `reconciliation/briefs/dialectician_round1.md` (`0200f5bc`).

## 2026-12-31 · L6 · Dialectician round 1 → round 2 launched
- Dialectician (`openai-codex/gpt-6.3-astra:max`) verdict recorded verbatim in
  `reconciliation/dialectician_round1.md` (`769d9d73`): **mixed evidence, biological
  association unresolved** — sequence-dependent misplacement reproduces the original
  overlapping-bin association; the cis-only contact-free model is incomplete (underpredicts
  clean-flank contacts); neither establishes how much similarity-dependent proximity remains.
- Key dialectician corrections accepted: clean-arm sim means 0.0909/0.0644 not 0.13–0.18;
  HG002 MAPQ>=1 retains 737 with rho 0.0558 (vs thinning mean 0.1446 → untested selection);
  D degree correlations inflated by zero-degree arms (33-row values ~0.30/0.34, 0.39/0.39);
  the revised PHR ratio was NOT independently reconciled (joint extra-edits>=3 vs per-mate
  margin>=3 differ: 2.962/1.990/1.512 vs 1.612/0.965/0.665); mouse masked raw-rate includes
  undefined zero-exposure cells; several report claims reversed/overstated.
- Round-2 orders written per lane (`briefs/lane_*_r2.md`, `70f63fa7`); five round-2 workers
  launched (`lunaroute/deepseek-4.1-flash:max`, workflow f9e0e131).

## 2026-12-31 · L7 · Parent intervention on Lane E round 2
- Lane E round-2 worker ran `find / -maxdepth 4 -iname '*HiC-Pro*'` (same failure mode as L2/L4).
  Killed (pids 729500/729501); steered to use `command -v HiC-Pro`, /opt, /usr/local, the
  round-1 commands.log and the sbatch headers. No recursive / or /moosefs scans permitted.

## 2026-12-31 · L8 · Parent intervention on Lane E round 2 (binary search)
- Lane E round-2 wrote /tmp/test_bsearch2.py doing a binary search by text-mode seek+readline on
  mouse_T2T/HiC/hicpro/hicpro_output_leptotene_rep1/hic_results/data/001/001.allValidPairs (35.8 GB).
  After 4 min it had read 158 GB (rchar, 4.4x the file): text-mode seek does not work, each probe
  re-reads. Killed (pid 762622); steered: one streaming pass per file filtered with LC_ALL=C
  grep/awk to the needed chrom pairs (time one file first), use the b6remap haploid contact tables
  for the first ask if they suffice, or find pre-summarised per-pair tables. Do not binary-search
  35 GB files.
- Lane B round-2's long bash was inspected and left running: whole-molecule thinning fit loop
  (contact_certain_ratio, ~63 cores, 118 MB, printing only at end).

## 2026-12-31 · L9 · Lane C round 2 long bash inspected (left running)
- `genome_edits.exhaustive` on CHM13.fa.gz (64 threads, ~24 cores) writing
  reconciliation/lanes/C/tmp/sim_edits_CHM13.tsv: legitimate whole-genome edit search for simulated
  reads (dialectician order C). File growing (55.7 -> 60.0 KB in 8 s), left running.
- Lane B round-2's second thinning-fit loop also left running (pid 823908, ~60 cores).

## 2026-12-31 · L10 · Lane D round 2 long bash inspected (left running)
- r2_known_attenuation.py (planted positive R=3 / neutral R=1 models through nested uniqueness
  filters; dialectician order D), single-threaded, log growing (2.37 -> 3.15 KB in 50 s), 18 of
  ~27 att configs printed. Left running.

## 2026-12-31 · L11 · Lane C HG002 edit search inspected (left running)
- genome_edits.exhaustive on HG002.fa.gz (~31 cores), output tmp/sim_edits_HG002.tsv growing;
  same as L9 (CHM13). Left running.

## 2026-12-31 · L12 · Lane E round 2 diploid feature pass inspected (left running)
- r2_diploid_feature_analysis.py (GATC cut distance, orientation, per-run targets and controls),
  ~103% CPU, reading (rchar 47.0 -> 47.2 MB in 5 s), log buffered, left running.

## 2026-12-31 · L13 · Round 2 complete; dialectician round 2 launched
- Round-2 lane reports committed (`c80d336e`); brief `7a8b6a10`; dialectician round 2 launched
  (`openai-codex/gpt-6.3-astra:max`, run 0760fd19).
- Round-2 headlines:
  - A: no near-specific excess: six-genome clean margin-3 mean rho 0.176 (0–100 kb) / 0.199
    (100–600) / 0.117 (600–1000); well-placed same-direction contacts 0.098/0.188/0.125 —
    distance-invariant, not PHR-local. HG002 MAPQ=0 carries rho 0.189 vs 0.077 for MAPQ>=1
    (genome-specific, ambiguity within chromosome end).
  - B: HG002 MAPQ>=1 exceptional (737 contacts, rho 0.056 vs thinning 0.144, z=-3.69); the
    association sits in MAPQ=0 (0.217 vs 0.143). CHM13 no exception (0.098 vs 0.097). PHR
    ratio attenuation: UNIQUE 0→1→3 reduces reads 8810→2679→722, ratio 2.962→1.758→1.612
    (mode 0) / 1.512→0.969→0.665 (mode 2); UNIQUE real selection retains top-similarity
    molecules preferentially while simulated exposure removes top-similarity preferentially.
  - C: the cis-only simulation is structurally empty after the margin filter (0/521 CHM13,
    2/290 HG002 survive vs 55%/83% of real clean-arm contacts). A similarity-neutral
    arm-propensity background predicts margin-3 maps within 0–7%; adding similarity improves
    held-out LL only modestly (ΔLL +11.2 at margin 3 vs +187.9 at margin 0). Flank-planted
    true contacts retain 92.5%/89.8% at margin 3 vs PHR-planted 10.8–12.4%. PHR ratio
    attenuation is a rule change (joint extra-edits>=3 vs per-mate margin).
  - D: corrected 33-arm universe diagnostics (degree–similarity 0.30–0.39, not 0.62–0.68);
    grouped CV held-out top ratios 1.061 [0.89,1.31] / 1.077 [0.88,1.39]; no distance
    interaction (-0.109 log, CI crossing zero); four-map PHR fit reproduced to 1e-15; planted
    positive model predicts persistence where observed falls 1.51→0.97→0.67.
  - E: on identical positive-exposure cells, haploid contact_sat0.5 20 kb real 0.879 vs far
    0.715/near 0.572 (within pp 0.820 vs 0.519/0.542); at 50 kb far matches real. Zero-exposure
    correction changes bin50keep rho 0.275–0.345 → 0.674–0.739. Diploid target molecules
    artifact-like: 0.80% same direction, 97.4% MAPQ<=1, 52% in haploid remap, 15.6% same arm,
    0.11% certain; a modest same-direction signal survives at ≥5 bin pairs (leptotene/diplotene
    0.24–0.25, p 0.004) from chr11p–chr12p and chr12p–chr18p.

## 2026-12-31 · L14 · Final reconciliation report and stepwise figures
- Dialectician round 2 verdict saved (`4eaaef96`); final standalone `reconciliation/REPORT.md`
  written with stepwise figures `figures/human_stepwise.{png,pdf}` and
  `figures/mouse_stepwise.{png,pdf}` (script make_stepwise_figures.py).
- Verdict (dialectician): human — substantial sequence-dependent misplacement + ordinary
  trans contacts is the leading explanation of the original strong measurement; a modest
  genuine association remains plausible; broad marginal association reproducible; preferential
  proximity attributable to PHR similarity not established. Mouse — stage-dependent/bouquet
  interpretation withdrawn; masked correlation genuine as map statistic but tied to
  artifact-like molecules; neither preferential meiotic proximity nor its absence demonstrated.
- One bounded follow-up recommended by the dialectician (human restricted-arm attenuation on
  common support; mouse chr12 exception; held-out count maps) — not run; recorded as open.
- Nothing in submission/ or response/ edited; no correspondence; no data released.

## 2026-12-31 · L15 · Operator ruling: per-arm effects are not a valid control
- Operator rejected the per-arm effect (one free effect per arm = the arm's total contact
  fitted from the same pair matrix) as a confounder control: under the hypothesis similarity
  produces contact, the arm total is partly the outcome (mediator). Recorded in REPORT.md §3:
  per-arm-adjusted 1.110/1.138 is internal sensitivity only; the marginal (no per-arm effect)
  estimates are primary: 1.551 (0–100 kb) / 1.740 (100–600 kb) six-genome flank; four-map PHR
  marginal 3.110/2.746/2.210 (joint), 2.496/1.963/1.569 (margin>=1), 2.226/1.479/1.001 (margin>=3).
  Valid control would need an external propensity.

## 2026-12-31 · L16 · Revised verdict after per-arm ruling
- Per-arm effects ruled not a valid control (L15): conditioning on an arm's total contact is
  conditioning on the outcome under the hypothesis. Marginal (no per-arm effect) estimates primary:
  six-genome flank 1.551 [arm 1.023–2.538; chr 0.972–2.689] 0–100 kb, 1.740 [1.134–2.849;
  1.032–2.998] 100–600 kb, 1.484 [0.883–2.467] 600–1000 kb; four-map PHR marginal
  3.110/2.746/2.210 (joint), 2.496/1.963/1.569 (margin>=1), 2.226/1.479/1.001 (margin>=3) for
  all arms / no acrocentric / no X/Y.
- Revised verdict: the association between PHR sequence similarity and contact density is
  established (positive in all six genomes; arm-bootstrap CI excludes 1 at 0–100 and 100–600 kb);
  whether it is preferential physical proximity localised to the PHRs or broader chromosome-end
  structure / shared measurement remains open (caveats: no distance decay 1.55/1.74/1.48;
  strictest per-mate uniqueness cell 1.001, CI 0.18–2.51, 722 reads; planted-positive model
  does not reproduce the observed attenuation).
- Annotated accordingly (dated head note, original text unchanged): dialectician_round2.md,
  lanes/D/report_r2.md, lanes/D/report.md, lanes/C/report_r2.md, lanes/B/report_r2.md.
  REPORT.md amended by the parallel worker.

## 2026-12-31 · L17 · Bringing the revised verdict into the manuscript and the letter
- Operator directed the revised conclusion be written into the paper, the letter to the editor
  and the response to the reviewer, with GLM-5.3 (lunaroute, max thinking) as writer, then a
  harmonization pass; the per-arm pitfall to be explained in the letter, not the manuscript.
- Two GLM-5.3 writers (98351f2a paper.tex; 2877514d RESPONSE_LETTER.md). Paper: abstract, Results
  contacts, Discussion, Methods density model (per-arm removed), Fig 3 legend rewritten to the
  marginal estimates and "association established; localization open". Letter: contact answers
  rewritten to the marginal numbers + new "What we tried and the per-arm caveat" paragraph.
- Harmonization pass (GLM-5.3, 3d57cd09) launched; its `find /gnu/store` (hung) was killed and
  steered to the exact texlive store paths for the build.

## 2026-12-31 · L18 · Harmonization pass complete; paper and letter committed
- GLM-5.3 writers' rewrite + harmonization pass committed (`fafbd840`): paper.tex and
  RESPONSE_LETTER.md now carry the revised verdict with the marginal (covariates-kept) estimates
  (four-map 2.8/2.4/2.0 -> 2.1/1.8/1.5 -> 1.6/1.2/0.9; six-genome flank 1.55/1.74/1.48 with arm
  bootstrap intervals). TP per-arm numbers in the letter only as internal sensitivity; manuscript
  has no per-arm mention. Build exit 0, 0 undefined, 73 pp.
- Harmonizer fixes: removed the per-arm-era "median ratio 1.5 by permutation" sentence and the
  per-arm community 1.8 sentence from paper.tex; four-map marginal ratios are now stated as
  point estimates (no resampling interval computed); interval statements reattributed.
- REPORT.md top/§5 aligned to the covariates-kept marginal (2.811/2.400/2.014 ...); intercept-only
  marginal kept as reference only.
- OUTSTANDING (flagged by harmonizer): Fig 3 + Source Data still carry per-arm estimates and must
  be re-rendered from the marginal tables (per-map marginal estimates for Fig 3b do not exist yet
  - need a contact_certain_ratio.py run without arm effects); planted-ratio calibrations in
  paper/letter were computed under the per-arm pipeline; scripts/ci/audit_groups/contact3d.py
  checks the old sentences.

## 2026-12-31 · L19 · Harmonization items I1–I4 resolved
- I1 Fig 3 + Source Data re-rendered from marginal estimates (four-map 2.811/2.400/2.014; per-map
  marginal; near rows 2.811/2.110/1.551/1.740/1.484; NA bars where no interval).
- I2 planted-ratio calibration sentences removed (per-arm pipeline); I3 contact3d audit updated
  (153/153); I4 wording fixes to paper/letter. Build exit 0, 0 undefined, 73 pp.
  Tracker HARMONIZATION_TRACKER.md updated to RESOLVED; commit c086f1cd.
- Note: in the six-genome clean-arm universe the acrocentric short arms are already excluded, so
  left_out=0 and left_out=1 rows of Fig 3c are equal; noXY (left_out=2) drops chrX_q/chrY_q.

## 2026-12-31 · L20 · R1-M5 reframed as a scope answer
- Operator position: the matched non-subtelomeric SD control (R1 major 5) is a scope request — a
  genome-wide survey of duplicated sequence, a paper of its own (whole HPRC, perhaps v3), not a
  matched subsample. Praise the referee's suggestion; state the claim is confined to the
  subtelomeric compartment; report the matched attempt as underpowered first pass, not a
  negative result.
- Edited RESPONSE_LETTER.md R1 major point 5 (praise + scope statement + 'claim confined to the
  subtelomeric compartment'; survey = all duplicated sequence across the pangenome) and the two
  paper sentences (Results 'Contacts between similar subtelomeres'; Methods 'Matched duplications').
  Build exit 0, 0 undefined, 73 pages.

## 2026-12-31 · L21 · Mouse: acknowledge a possible real stage signal, keep the retraction
- Operator position: the stage change across meiosis was what convinced us; it could be a real
  biological signal (increased availability of this chromatin for capture at zygotene/pachytene),
  but by every check here it is not the human-like similarity-contact pattern, and mouse short-read
  maps do not have the resolution to test that.
- Added one paragraph in RESPONSE_LETTER.md R1 major point 6 (stage ordering 0.40/0.58/0.63/0.33 at
  20 kb tracks satellite share 74.7/82.4/83.5/79.2%; gone at 50 kb 0.34/0.32/0.36/0.34, with
  satellite bins masked 0.804/0.807/0.790/0.801, q-q flat 0.55/0.52/0.54/0.54; cannot separate
  capture from contact).
- Added a Results sentence (same numbers), a clause in the two Discussion limitation sentences, and
  a Methods 'Mouse' sentence with the 50 kb and masked values.
  Build exit 0, 0 undefined.
