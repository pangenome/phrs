# The matched-SD control: assay-dependent specificity

Andrea built the matched-SD control the referee asked for, under
`paper_prep/_brainstorming/matched_sd_control/`, with per-dataset contact summaries. This note records
what it shows, because it decides how the specificity claim can be written.

## What the control is

`{hg002,chm13}_msd_cen_c0.5.pairs.tsv` - pairs of segmental duplications drawn as controls for the PHR
pairs, matched at a caliper of 0.5 on identity, length and copy number, with pericentromeric loci excluded
(`cen_c0.5`). Contact summaries exist for four assays (HG002 Hi-C, CHM13 Hi-C, HG002 Pore-C, HG002 CiFi),
two bin sizes (20 and 50 kb) and three mappability treatments (none, MAPQ >= 1, MAPQ >= 2, and MAPQ >= 2
with `madmax0`).

## Result: the contrast depends on which assay

PHR minus matched-control difference in Spearman rho, with 95% CI:

| dataset | contrast | CI | verdict |
|---|---|---|---|
| hg002_porec_20000 | **+0.227** | [0.128, 0.317] | **positive** |
| hg002_porec_50000 | **+0.219** | [0.119, 0.311] | **positive** |
| hg002_cifi_mq0_20000 | **+0.230** | [0.128, 0.338] | **positive** |
| hg002_cifi_mq0_50000 | **+0.155** | [0.038, 0.273] | **positive** |
| hg002_cifi_20000 | **+0.145** | [0.058, 0.236] | **positive** |
| hg002_cifi_50000 | **+0.120** | [0.032, 0.213] | **positive** |
| hg002_hic_mapq2_20000 | +0.130 | [0.003, 0.248] | marginal |
| hg002_hic_mapq2_50000 | +0.110 | [-0.007, 0.224] | null |
| hg002_hic_20000 | -0.010 | [-0.118, 0.109] | null |
| hg002_hic_50000 | -0.004 | [-0.119, 0.118] | null |
| hg002_hic_mapq1_* | +0.07 | spans zero | null |
| chm13_hic_mapq2_madmax0_* | +0.09 | spans zero | null |
| chm13_hic_20000/50000 | -0.012 / -0.070 | spans zero | null |
| **chm13_hic_mapq2_20000** | **-0.402** | [-0.578, -0.214] | **negative** |

**Specificity is demonstrated in the two long-read multi-way assays (Pore-C, CiFi) and not in Hi-C.**

## Two things to check before interpreting that

1. **The matching is not adequate.** From `hg002_msd_cen_c0.5.balance.tsv`, standardized mean
   differences against the PHR set are **-0.63 (identity), -0.48 (log length), -0.39 (log copies)** for the
   matched controls; |SMD| < 0.1 is the usual standard. The controls are systematically lower-identity,
   shorter and lower-copy, so the contrast is not yet a matched comparison.
2. **The CHM13 Hi-C MAPQ >= 2 row is degenerate, not evidence against.** There the PHR rho itself collapses
   to -0.009 while the control stays at 0.393, which is what aggressive MAPQ filtering does to a region
   whose reads are intrinsically multi-mapping - the same argument we make for why a MAPQ-strict filter
   deletes the subtelomere rather than controlling it. That row should be excluded from the summary, or
   reported as a demonstration of the filter's cost.

## Consequences

- The specificity claim **cannot** be made on Hi-C. It can be made on **Pore-C and CiFi**, where the
  matched contrast is +0.12 to +0.23 with CIs excluding zero, and where the same pattern appears at both
  bin sizes and under the unfiltered treatment.
- Before that is written, the matching should be redone to |SMD| < 0.1 (caliper on identity, exact or
  nearest-neighbour without-replacement on length and copy number), because as it stands a referee can
  object that the control is not a control.
- If improved matching keeps the Hi-C null and the Pore-C/CiFi positive results, the honest sentence is
  assay-specific: proximity-ligation Hi-C does not resolve the compartment, whereas multi-way contact
  ligation does. That is a finding about the assays, not a caveat about the claim.
