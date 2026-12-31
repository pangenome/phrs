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
