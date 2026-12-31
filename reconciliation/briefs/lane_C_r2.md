# Lane C — round 2: can the neutral mixture predict the observed maps?

Read `reconciliation/lanes/C/report.md`, `reconciliation/dialectician_round1.md`, then do this.
Write `reconciliation/lanes/C/report_r2.md`.

## The dialectician's order (verbatim)
**C — Can the neutral mixture predict the observed maps?** Reuse `flank_bridge/step2b` seeds and
the documented `fb_sim_exact.sbatch` profiles/depth. Regenerate selected reads deterministically
where sequence is missing; compute the same whole-genome alternatives and filters on simulated
and real reads. Plant contacts in **flank**, not just PHR, intervals. Estimate a
similarity-neutral trans background from independent or held-out arm/distance data, then compare
it with an added similarity effect. Specifically audit 10q–4q and 1p–8p, almost eliminated by
margin 3, versus low-similarity 12q–4p, retained 5/6 and 13/16 despite zero simulated contacts
(`C/tables/armpair_real_vs_sim.tsv:741,823,1040,2031,2116,2344`). Require predictive agreement,
not a fitted global rescaling.

## Corrections / the key missing piece (dialectician)
- the missing competitor is misplacement **plus ordinary trans contacts with no similarity
  preference**; a cis-only simulation omits ordinary interchromosomal ligations; its failure on
  absolute counts does not establish similarity-dependent proximity.
- clean-arm simulation means are 0.0909/0.0644 (not 0.13–0.18); real-thinned 0.0760/0.0875.
- raw simulated-zero share reversed: complements are 52.9%/72.6%; balanced-weight shares
  60.6%/74.9% are correct.
- real whole-genome `.wgh` vs simulated end-only `.check` comparison: zero whole-chromosome
  alternatives in simulations is unsupported by an end-only check; and `02_sim_exact.py:125-151`
  repeats unfiltered truth-class counts at every MAPQ threshold.
- planted denominator labels (pre/post genome search); hypothetical margin-1 loss bound 33.6%,
  not 44.6%.
- **most important:** the revised PHR ratio was not independently reconciled. Joint extra-edits
  ≥3 vs per-mate alternative-placement margin ≥3 are different rules. On planted HG002 the
  former retains 8,116 correct and 7,688 incorrect arm assignments; the latter 1,158 correct, 0
  incorrect. Ratios:
  | selection | All | no acro-p | also no X/Y |
  | joint extra-edits>=3 | 2.962 | 1.990 | 1.512 |
  | also each mate own-arm better, margin>=1 | 1.758 | 1.223 | 0.969 |
  | also each mate margin>=3 | 1.612 | 0.965 | 0.665 |
  (`data/audit_sources/contact3d/ratio/main.tsv:1-3,190-192,371-373`; `more.tsv:1-3,1691-1693,3301-3303,3482-3484`).
  `inter.tsv` uses interior-only alternatives, not a replication of `more.tsv`.

## Deliverable
`reconciliation/lanes/C/report_r2.md` + r2_* tables/scripts; commands.log. End with
**What this establishes**, **What remains uncertain**.
