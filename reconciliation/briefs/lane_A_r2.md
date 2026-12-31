# Lane A — round 2: where does the residual reside?

Read `reconciliation/lanes/A/report.md`, `reconciliation/dialectician_round1.md`, then do this.
Reply by appending a new file `reconciliation/lanes/A/report_r2.md` (do not edit the round-1 files).

## The dialectician's order (verbatim)
**A — Where does the residual reside?** Use `realdist/neighbours/{G}.places.tsv.gz`, the 5-Mb
exclusions and fixed final33 similarity. Produce the same eligible arm-pair rows for 0–100,
100–600 and 600–1,000 kb across six genomes, with counts, direction, MAPQ, margin, exposures
and zeros. Separate Xq and partial-overlap sensitivity; reconcile HiC-Pro versus realigned
boundary contacts by read ID. A near-specific excess among well-placed ligation-compatible
contacts favors localization; distance-invariant or ambiguity-specific effects favor alternatives.

## Corrections to make in your own report (dialectician)
- "clean" definition reversed in your opening summary (fully PHR-covered arms are excluded; Xq
  remains; 5q still 15% overlap in one end in each genome: dropping 5q gives 0.100/0.189).
- the asserted fixed 25-kb overhang on each side is wrong; overhang depends on edge modulo 50 kb
  (e.g. CHM13 11p flank starts 236,736 → 36,736 bp PHR-side overhang).
- HG002 margin 3: 882 finite-weight contacts on all arms give rho 0.393, 877 on clean arms give
  0.143; nonzero-only rho 0.126 vs 0.119.
- HiC-Pro vs realigned-places 0.1433 vs 0.1455; choose a convention and report it consistently.
- do not state "simulation overlap identifies artifact and exceeding simulation identifies
  genuine contact" as a rule.

## Deliverable
`reconciliation/lanes/A/report_r2.md` + tables under `reconciliation/lanes/A/tables/` (prefix r2_),
scripts under `reconciliation/lanes/A/scripts/` (prefix r2_); commands in commands.log.
End with: **What this establishes**, **What remains uncertain**.
