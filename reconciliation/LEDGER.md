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
