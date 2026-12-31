# Lane B — Separate loss of information from removal of artifacts

Read `reconciliation/briefs/COMMON.md` first.

## Goal
For every filter, decide whether the change in the observed effect is more than expected from the
**loss of information alone**: compare the actual filtered result with repeated random subsets of
the pre-filter contact universe at the same retained count (preserving molecular sampling units,
weights, sample structure), analysed with the original statistic.

## Steps
1. Reconstruct the pre-filter contact universe for the exact 0–100 kb flank window and the original
   50 kb bins (see Lane A / COMMON for data: `data/audit_sources/flank_bridge/`,
   `simhic_final33/flank_bridge/step3/pairs_flank_*.v3.tsv.gz`, `series2_*`, `thin2_*`).
2. For each filter (MAPQ>=2, own edits, overlap, duplicates, margin 0/1/2/3/9, clean arms)
   and cumulatively, draw many random subsets of the pre-filter contacts with the same retained
   count (and the same arm-pair structure/weights) and compute the original Mantel Spearman.
   Compare the actual filtered effect to this thinning distribution (percentile, z, probability).
   Use deterministic seeds.
3. Report **retention** of contacts by: similarity class of the arm pair (most-similar quarter,
   third quarter, less-similar half; and continuous Jaccard), arm, mappability, sequence
   composition (PHR-side vs outside), contact weight.
   Key question: are nearly identical PHR pairs preferentially lost by the filters?
4. Quantify separately what happens to: effect magnitude, uncertainty, number of empty arm pairs,
   coverage - not only significance.
5. Evaluate whether MAPQ and edit margin capture different information or select different
   subsets (overlap of retained contact sets; conditional retention). Test calibrated placement
   probabilities / weighted contacts (e.g. weight by edit-margin-based placement probability) if
   the data allow, as accuracy-retention tradeoffs. Do not assume one fixed edit-distance gap
   is appropriate across technologies (Hi-C vs Pore-C vs CiFi).

## Deliverables (in `reconciliation/lanes/B/`)
- `report.md`, tables (`tables/thinning_vs_filter.tsv`, `tables/retention_by_similarity.tsv`),
  scripts, commands.log. State clearly: is the observed drop in the association explained by
  information loss alone (yes/no/how much)?
