# Lane E — round 2: does the mouse artifact account for the original masked result?

Read `reconciliation/lanes/E/report.md`, `reconciliation/dialectician_round1.md`, then do this.
Write `reconciliation/lanes/E/report_r2.md`.

## The dialectician's order (verbatim)
**E — Does the mouse artifact account for the original masked result?** First use the existing
`b6remap/contact*` and `nocontact/contact_*` tables on identical positive-exposure intersections,
retaining valid zero-contact cells. Then recover the original diploid supporting molecules from
targeted `mouse_T2T/HiC/hicpro/hicpro_output_<run>/hic_results/data/001/001.allValidPairs` inputs,
beginning with the four informative q–q pairs and the highest-contributing masked pp/pq cells.
Compare directions, cut distances, placement alternatives and duplicates against matched ordinary
high-confidence trans and short-cis pairs from the same libraries. Report replicate-specific
effects and the 0.5/1/2-kb sensitivity. If the original masked cells have the same artifact
signature, the reconciliation is strong; if adequately exposed ligation-compatible cells retain a
contrast, preserve it.

## Corrections (dialectician)
- the published diploid 49-PHR analysis, haploid 27-end remap and raw orientation comparison are
  not interchangeable; even haploid masked real vs simulated use 206 vs 120/187 arm pairs; the
  near/far simulations are single controls repeated in the stage table.
- `E/scripts/build_arm_reconciliation.py:203-214,227-237` assigns zero contact rate when masked
  exposure is zero; five shared p arms have zero retained-bin exposure → claimed masked raw-rate
  contrast over 319 pairs includes structurally undefined rates; recalculate.
- 20-kb masked correlation is composition-sensitive (leptotene 0.804 pooled vs 0.486/0.470/0.549
  within pp/pq/qq; ≥5 bin pairs → 26 pairs, rho 0.537; 50 kb masked 0.113-0.299 on 77 pairs) →
  demonstrates sensitivity, not a quantified inflation mechanism.
- q–q: two of the four positive-similarity published q–q pairs involve 17q (absent from the
  haploid PHR set); shared q–q raw counts are 273-461 not 325-461.
- the simulation supports ~50% direction expectation, not absolute cut-site sensitivity of this
  library; "not both satellite" ≠ "both nonsatellite"; 67 selected / 35 same-direction are
  candidates under a rule, not an upper bound on genuine ligations.

## Deliverable
`reconciliation/lanes/E/report_r2.md` + r2_* tables/scripts (prefix r2_); commands.log. End with
**What this establishes**, **What remains uncertain**.
