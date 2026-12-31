# Lane A — Reconcile the human flank analysis

Read `reconciliation/briefs/COMMON.md` first.

## Goal
Reconstruct the original flank analysis exactly from source data, then build the sequential bridge
from the original statistic to the revised one **one methodological change at a time**, and verify
the December 30 flank-bridge claims independently.

## Steps
1. **Recover the original matrices and statistic exactly.** The original flank result is in
   `scripts/hic/bw_mantel_pairsets.tsv` (see `scripts/hic/bw_mantel_pairsets.py` and the
   builder `scripts/community/analyze_hic_communities.py` or the flank-specific scripts).
   Identify exactly: the arm-pair universe (803 HG002 / 688 CHM13 inter-chromosomal arm pairs),
   the similarity measure (arm-level Jaccard distance), the contact matrix and normalisation
   (ICE balanced, arm-level sums / length), the flank windows (50 kb bins immediately
   centromere-ward of the PHR), and how zero-contact pairs were handled.
   Reproduce 0.524 (HG002) and 0.533 (CHM13) at 50 kb; also 20 kb, 10 kb; B/W values.
   Find where the per-pair matrices are (moosefs `simhic_final33/`, `HiC/`, flank bridge
   `step3/pairs_flank_*.v3.tsv.gz`, `data/audit_sources/...`); check provenance hashes.

2. **Sequential bridge** (record rho, n_pairs, n_arms, empty pairs, coverage at every step):
   a. original overlapping 50 kb bins (published);
   b. exact adjacent 0–100 kb windows, both mates inside (all arms);
   c. exclude/stratify sequence still classified PHR in the extended (5 Mb) call:
      arms whose flank is 100% PHR -> `armsets_phrflank.tsv` (clean arms);
      report also clean arms without acrocentric and sex chromosome arms;
   d. one filter at a time then cumulatively: MAPQ>=2; own-placement edit limit (<=10);
      no overlapping mates; no duplicate molecules (copies); alternative-placement edit
      margin 0, 1, 2, 3, 9.
   Repeat at 20 kb and 10 kb; finer resolutions if useful. Record *why each contact disappears*.

3. **Verify the December 30 bridge claims independently** (do not just read the tables — recompute
   from source where possible): the coordinate correction (whole 50 kb bins overlap the 100 kb
   window: what share of the weight is PHR-side sequence on the PHR side? side_shares.tsv says
   73.8% CHM13 / 37.7% HG002), the clean-arm list (armsets_phrflank.tsv + 5 Mb call table
   `flank5mb/sat5mb/full5mb48/F001full.f773342.all18794.calls.tsv`), the filter implementation
   (check the scripts against the tables), and the checkpoints: clean arms exact window
   0.160 HG002 / 0.101 CHM13; margin 3 0.143 / 0.110. Report every discrepancy.

4. **Quantify**: share of sequence on the PHR side vs genuinely outside; haplotype/reference
   differences (HG002 vs CHM13, other genomes if present); influence of individual arms
   (leave-one-arm-out on rho).

5. Extend the validated analysis to other available genomes if the data exist (the six genomes
   are CHM13, HG002, HG00658, NA19036, HG02148, HG02559; `flank_bridge/data_fb` has them).

## Deliverables (in `reconciliation/lanes/A/`)
- `report.md`: stepwise table (step, n pairs, n arms, empty pairs, rho, [interval], p), what each
  change does, exact numbers, what is established / uncertain / what would distinguish.
- `tables/series_bridge.tsv` (machine readable).
- scripts + `commands.log`.
