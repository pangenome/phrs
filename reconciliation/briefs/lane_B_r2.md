# Lane B — round 2: is selection at MAPQ >= 1 exceptional?

Read `reconciliation/lanes/B/report.md`, `reconciliation/dialectician_round1.md`, then do this.
Write `reconciliation/lanes/B/report_r2.md` (do not edit round-1 files).

## The dialectician's order (verbatim)
**B — Is selection at MAPQ ≥1 exceptional?** Run the existing thinning analysis at ≥1, within
margin ≥3 and separately on its complement, with the same counts and weights. Report occupancy
versus positive-cell correlation and the four joint MAPQ/margin strata. Repeat the main PHR
selection change by thinning whole molecules within assay, not monomer pairs independently.
Attenuation beyond matched loss establishes selective removal; C must determine whether it
removes genuine or misplaced contacts.

## Corrections to make (dialectician)
- MapQ≥2 in HG002 clean arms is 26/1435 = 1.8% (not ~1/16). MAPQ≥1 retains 737 and gives rho
  0.0558; on the edits/overlap-filtered base 612 contacts rho 0.0510; at retained count 749
  your own thinning mean is 0.1446 SD 0.0238 → ≥1 is an important untested selection effect.
- arm-pair-stratified thinning fixes the observed retained counts per pair: it diagnoses
  within-pair weighting, not whether retention is unbiased.
- label the 37.66% balance-weight PHR-side share and the 42.2% normalized matrix contribution
  separately (both compatible).
- calibrated flank placement probabilities are sensitivity calcs from the PHR-planted population,
  not measured flank probabilities.

## Deliverable
`reconciliation/lanes/B/report_r2.md` + r2_* tables/scripts; commands.log. End with
**What this establishes**, **What remains uncertain**.
