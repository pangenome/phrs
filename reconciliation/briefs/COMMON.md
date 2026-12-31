# Common instructions for all reconciliation workers

Repo: `/home/erikg/phrs`, branch `contact-reconciliation` (based on `origin/main` = 491358b8).
Read first: `reconciliation/AGENDA.md`, `reconciliation/LEDGER.md`.

## Rules
- Do NOT edit `submission/`, `response/`, or any existing manuscript file. Do not run git (the parent commits).
- Work only inside your own lane folder: `reconciliation/lanes/<LETTER>/`.
  Put `report.md` there, tables in `tables/*.tsv`, scripts in `scripts/`, command log in `commands.log`.
- Deterministic seeds; record every command; machine-readable tables.
- Reuse existing data/scripts/intermediates before new computation. Data may be on moosefs:
  `/moosefs/guarracino/HPRCv2/PHR_III/` (reachable) and in the repo (`data/`, `scripts/`, `data/audit_sources/`).
- Report contrary results; do not optimise for either conclusion. If underpowered, say which
  models remain distinguishable and which do not.
- No p=0.05 decision rule: report effect sizes, intervals, n, identifiability.
- The dialectician will review your report and ask what additional observation would distinguish
  the competing explanations. Leave enough detail (exact tables, paths, numbers) for reproduction.
- End `report.md` with: **What is established**, **What is uncertain**, **What would distinguish**.

## Key starting points (commit; sha)
- original flank Mantel: `scripts/hic/bw_mantel_pairsets.tsv` (exists on this branch), values at commit fcee68cb
  HG002 0.524, CHM13 0.533 (50 kb, inter-chromosomal arm pairs); 20 kb 0.447/0.443; 10 kb 0.383/0.319.
- 2026-12-26 read-level revision: commit d91b3ee7
- 2026-12-30 flank bridge: commit 1e3fe3ac, files `data/audit_sources/flank_bridge/`, plus moosefs
  `/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/flank_bridge/` (scripts/, tables/, docs/FINDINGS.md,
  docs/FINAL_TABLE.md, docs/TRACE.md, REPLY.md, data_fb/, step2/, step2b/, step3/, step6/, point1-3/).
- current head: 491358b8.
- mouse satellite masking: `scripts/mouse/satmask/` (mantel_all_summary.tsv, mantel_unmasked_on_satpairs.tsv, ...)
- numbers: `data/audit_sources/{contact,contact3d,contact_methods,...}` each with `MANIFEST.tsv` (origin path + md5).
- raw simulation and read-level outputs: `/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/`
  (certain/, ctl/, realdist/, twin/, mapq_sweep/, flank_bridge/, numbers_files/, corrected/ ...).

## Known checkpoints to reproduce (do not trust them — verify)
- original flank Mantel 0.524 (HG002) / 0.533 (CHM13) at 50 kb.
- exact 100 kb 0-100 kb windows, both mates inside: all arms 0.342 (HG002) / 0.202 (CHM13);
  clean arms (without arms whose 100 kb flank is still PHR in the 5 Mb call) 0.160 / 0.101;
  at edit margin 3: 0.143 / 0.110.
- clean arms: CHM13 13p, 14p, 15p, 21p, 22p, Xp; HG002 same + Yp, Yq (see armsets_phrflank.tsv).
- 50 kb flank bins contain PHR-side sequence: 73.8% of weight in CHM13, 37.7% in HG002 (side_shares.tsv).
- Contact-free simulations reproduce the original overlapping-bin flank correlation (0.52-0.54 CHM13, 0.50-0.51 HG002).
- Mouse: 318 retained arm pairs at 20 kb, masked ~0.80; later: 5.05M of 6.27M nominal interchromosomal PHR
  read pairs have both mates on minor satellite, 99.89% opposite repeat-unit orientation.
