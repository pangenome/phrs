# Is the similarity-contact association a repeat-clustering artefact? Partial Mantel test

> **RECONCILED 2026-11-29.** This note reports an independent, deliberately *coarse* partial Mantel
> (456 arm pairs, three covariates) that was run before Andrea's version landed. **Her analysis is the
> reference** and supersedes the numbers in the Results table below: 803 pairs, twelve covariates, and
> critically **contact propensity**, which is the strongest confound in the data (rho = +0.32 to +0.52
> with contact) and which my model omitted. With it included the association attenuates by 0.04-0.06
> rather than by 0.002, so my correction was too weak.
>
> | dataset | simple Mantel | **partial (hers, 12 covariates)** |
> |---|---|---|
> | CHM13 Hi-C | 0.748 | **0.684** |
> | HG002 Hi-C | 0.657 | **0.619** |
> | HG002 CiFi | 0.304 | **0.260** |
>
> Source: `paper_prep/_brainstorming/clean28_contact/armcov_final/armcov_rep.inter.txt`. Her repeat
> covariates also come from a pooled 12-individual source because, in her words, "HG002 RepeatMasker L1
> unusable" - so the L1 column here (from the HG00232 RepeatMasker BED) should not be reused.
>
> **The conclusion is unchanged and now rests on the stronger model:** the similarity-contact
> association survives control for compartment, Alu, L1, arm type, PHR length, chromosome size and
> contact propensity, so it is not a repeat-state or compartment artefact. What follows is kept as the
> independent replication and as the record of what the coarse model looked like.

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

| Mantel test (**coarse model: 456 pairs, 3 covariates, no contact propensity**) | r | p |
|---|---|---|
| simple, jaccard ~ contact | +0.754 | 0.0001 |
| partial, controlling \|dAlu\|, \|dL1\|, \|dcomp\| | +0.756 | 0.0001 |
| partial, controlling mean Alu, mean L1, mean e1, same-compartment | +0.758 | <1e-4 |

## Reading

**These are the coarse-model numbers; the reference values are in the box at the top.**

**The repeat-clustering signature is present and small.** Alu-rich chromosome ends do contact each other
more (r = +0.150, p = 0.0011), and Alu-rich pairs are also slightly more similar in sequence (mean Alu vs
jaccard r = +0.078). That is the Lu et al. 2021 effect, visible in this dataset.

**It does not explain the result, though the coarse model overstates that.** Controlling for repeat
content and compartment leaves the association at r = +0.756 to +0.758 against +0.754 uncontrolled in
this model - a change of 0.002 - but that model omits contact propensity, and Andrea's fuller model
attenuates the association by 0.04-0.06 (0.657 -> 0.619 in HG002 Hi-C, 0.748 -> 0.684 in CHM13 Hi-C).
The correct statement of magnitude is hers, not mine. So the proximity result is not a repeat-state artefact, and the A/B compartment assignment is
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
