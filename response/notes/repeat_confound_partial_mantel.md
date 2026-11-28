# Is the similarity-contact association a repeat-clustering artefact? Partial Mantel test

Andrea's revision plan listed a "planned check: a partial Mantel that also controls for A/B compartment and
Alu/L1 density of each PHR". This note reports that check, run on HG002.

## Data

- **Similarity and contact**, arm level: `seqlevel_correlation_test/HG002_hic_20000bp_seqlevel.tsv`
  aggregated to unordered arm pairs (mean jaccard, mean `hic_contact_norm`), 456 pairs.
- **Alu and L1 density per arm**: from the HG00232 hap1 RepeatMasker BED (S3, HPRC release 2,
  `RepeatMasker.bed`, 420 MB), intersected with the *same* 41 terminal 500 kb windows used by the analysis.
  Median Alu 10.6% (range 3.3-26.8%), median L1 15.6% (range 4.3-44.6%).
- **Compartment**: `compartment_analysis.tsv`, PAT haplotype, mean first eigenvector per arm.

Covariates are used two ways, because they test different mechanisms:
- **absolute difference between the two members** (`|dAlu|`, `|dL1|`, `|dcomp|`) tests "pairs that are
  *similar in* repeat content contact more";
- **pair mean** (`mean Alu`, `mean L1`, `mean e1`) plus a same-compartment indicator tests "repeat-rich
  ends contact each other" - the homotypic-clustering mechanism of Lu et al. 2021.

## Results

| covariate vs contact | r | p |
|---|---|---|
| \|dAlu\| | -0.006 | 0.90 |
| \|dL1\| | +0.063 | 0.18 |
| \|dcomp\| | -0.025 | 0.59 |
| **mean Alu** | **+0.150** | **0.0011** |
| mean L1 | -0.084 | 0.07 |
| mean e1 | +0.077 | 0.10 |
| same compartment (A/B) | -0.021 | 0.68 |

| Mantel test | r | p |
|---|---|---|
| simple, jaccard ~ contact | +0.754 | 0.0001 |
| partial, controlling \|dAlu\|, \|dL1\|, \|dcomp\| | +0.756 | 0.0001 |
| partial, controlling mean Alu, mean L1, mean e1, same-compartment | +0.758 | <1e-4 |

## Reading

**The repeat-clustering signature is present and small.** Alu-rich chromosome ends do contact each other
more (r = +0.150, p = 0.0011), and Alu-rich pairs are also slightly more similar in sequence (mean Alu vs
jaccard r = +0.078). That is the Lu et al. 2021 effect, visible in this dataset.

**It does not explain the result.** Controlling for it leaves the similarity-contact association at
r = +0.756 to +0.758 against +0.754 uncontrolled: the confound accounts for essentially none of the
association. So the proximity result is not a repeat-state artefact, and the A/B compartment assignment is
not driving it either.

## Scope of this test

1. **Arm level, one genome, Hi-C only.** The pair-level matched-SD control in
   `paper_prep/_brainstorming/matched_sd_control/` is a different and complementary test, and its matching
   is not yet adequate (|SMD| 0.39-0.63), so the two should be reported as separate lines of evidence, not
   pooled.
2. **Density is a proxy for the mechanism, not a test of it.** Alu/L1 density bounds the homotypic-clustering
   explanation but says nothing about repeat RNA mediation directly; an RNA-dependence experiment would be
   needed for that.
3. **Directionality is untouched.** These tests concern whether similarity predicts contact. They do not
   distinguish exchange causing proximity from proximity permitting exchange.

## Reproduction

Covariates: HG00232 hap1 RepeatMasker BED from
`https://human-pangenomics.s3.amazonaws.com/working/HPRC/HG00232/assemblies/release2/annotation/repeat_masker/HG00232_hap1_hprc_r2_v1.RepeatMasker.bed`
(420 MB, plain text; columns 7-8 are class and family, `Alu` = SINE/Alu, `L1` = LINE/L1). Arm windows from
the analysis' own window names. Mantel: 10,000-20,000 label permutations, partial Mantel by residualising
both axes on the covariates.
