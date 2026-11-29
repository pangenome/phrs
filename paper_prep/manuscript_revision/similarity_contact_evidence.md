# Sequence similarity vs 3D proximity of PHRs: checks for the revision (R1-M4, R1-M5, R3-M3)

Status 2026-11-29 09:50 MST. All numbers come from the paper's scripts and pipelines, rerun on octopus. Every number below is printed by `scripts/hic/similarity_contact_numbers.py` from files in the repository (output: `similarity_contact_numbers.md` next to this file); the source files not produced in the repository are collected by `scripts/hic/sc_collect.sbatch` into `paper_prep/_brainstorming/similarity_contact_sources/`. The only exceptions are the operational facts about the failed Pore-C rerun in section 9 (from sacct and stat on 2026-11-27). Tables and scripts are in `paper_prep/_brainstorming/sim_hic_null/`, `paper_prep/_brainstorming/matched_sd_control/` and `scripts/hic/`.

## Bottom line: does this hurt the paper?

No. The central claim, that chromosome ends with more similar PHRs are closer in the nucleus, passes the test the referees asked for. But one argument in the paper is wrong and must go, and the Hi-C numbers have to be reported smaller.

Good for us.

1. The signal survives the removal of mapping errors. We subtracted the largest number of false contacts that read-level simulations with realistic errors predict, and reran the paper's statistics. All stay significant (p < 0.0001):

   | Assay | Mantel in the paper (50 kb / 20 kb) | After removing the expected errors (50 kb / 20 kb) |
   |---|---|---|
   | Hi-C HG002 | 0.657 / 0.648 | 0.404 / 0.574 |
   | Hi-C CHM13 | 0.656 / 0.721 | 0.468 / 0.661 |
   | Pore-C HG002 | 0.486 / 0.476 | 0.479 / 0.473 |
   | CiFi HG002, multi-mapping reads kept | 0.440 / 0.512 | 0.427 / 0.502 |
| Pore-C HG002, multi-mapping reads kept | 0.567 / 0.691 | 0.546 / 0.684 |

2. The effect is specific to PHRs (R1-M5, section 4). In the assays that keep only uniquely mapped reads, PHRs lie above matched non-subtelomeric segmental duplications (Pore-C rho 0.420 against 0.202, CiFi 0.191 against 0.071). Among pairs that share sequence, more similar PHRs are closer, and more similar control duplications are not (Pore-C 0.365 against -0.005, CiFi 0.168 against -0.056).
3. Hi-C with uniquely mapped reads only keeps the signal: Mantel 0.487 in HG002 and 0.503 in CHM13 once cooler's balancing no longer masks PHR bins (section 3).
4. The partial Mantel controlling for arm type, acrocentric and X/Y arms, PHR length, chromosome size and contact propensity stays at 0.28-0.68 (R3-M3, section 5).
5. The paper's numbers reproduce byte for byte, and we now have the read-level simulations the referees asked for, so the rebuttal can answer with numbers.

Bad for us, all fixable.

1. One argument in the paper is wrong. Results lines 344-353 and Methods lines 1130-1133 say that multi-mapping reads can only weaken the signal, so the observed value is a lower bound. Simulations show the opposite: mapping errors alone, with no true contact between ends, give a Mantel of 0.755-0.815 in Hi-C and 0.643 in Pore-C, because a read from one PHR lands on the most similar PHRs. A referee who ran the simulation would find this. The planned rebuttal for R1-M4 uses the same argument and must change (section 11).
2. In Hi-C a large part of the contact between PHRs is artefactual: up to 56% in HG002 and up to 86% in CHM13 (section 7). The raw Hi-C Mantel values overstate the effect, and the error-corrected values above are the ones to report.
3. In Hi-C, PHRs behave like matched segmental duplications (0.488 against 0.492), because multi-mapping makes any similar pair of duplications look close. The specificity claim has to rest on Pore-C and CiFi (section 4).
4. The Methods say that Pore-C and CiFi keep multi-mapping reads; they keep only uniquely mapped reads (section 2).
5. In Pore-C the uncertainty is wide: mapping errors may explain 9.0-82.0% of the contacts between PHRs, even with uniquely mapped reads (section 7). After removing the upper bound the Mantel still stays at 0.479.

What to change: remove the lower-bound paragraph, correct the Methods, report the error-corrected Mantel next to the original one, add the matched duplication control, and rest the specificity on Pore-C and CiFi (full list in section 11). The main limit of the whole analysis is that it assumes the simulated reads err like the real ones; we built them from error profiles of real reads and they match, except that simulated Pore-C monomers are soft-clipped less (2.4% against 7.1%). The Pore-C rerun with multi-mapping reads gives the same pattern as CiFi: the corrected Mantel is 0.546 at 50 kb and 0.684 at 20 kb, above the unique-read value of the paper (section 9).

Literature on repeat clustering and 3D contact (for the Alu question): [paper_prep/lit_review/topic_15_repeat_clustering_3d.md](https://github.com/pangenome/phrs/blob/main/paper_prep/lit_review/topic_15_repeat_clustering_3d.md), 21 papers retrieved from PubMed on 2026-11-28, with BibTeX next to it.

- Lu et al. 2021 (Cell Res, [10.1038/s41422-020-00466-6](https://doi.org/10.1038/s41422-020-00466-6)) show that L1 and Alu cluster with their own kind and predict Hi-C compartments, but they count repeat density per 10-100 kb bin. None of the 21 papers measures contact between individual near-identical copies on different chromosomes, so the Alu/L1 model explains compartments, not the PHR pair-by-pair correlation.
- McGinty et al. 2025 (CiFi, [10.1038/s41467-025-66918-y](https://doi.org/10.1038/s41467-025-66918-y)): in segmental duplications and centromeres 33-37% of Illumina Hi-C reads reach MAPQ >= 1, against 83-89% of CiFi segments. This supports resting the specificity on Pore-C and CiFi.
- Zuo et al. 2021 (mouse meiosis, [10.1038/s41467-021-26033-0](https://doi.org/10.1038/s41467-021-26033-0)): ends of non-homologous chromosomes align over about 20% of chromosome length at leptotene and zygotene, about 5% in the Sun1 mutant.
- Tam et al. 2004 ([10.1083/jcb.200403128](https://doi.org/10.1083/jcb.200403128)): 4q35 sits with peripheral heterochromatin unlike most telomeres, a non-homology reason for 4q/10q (C1) proximity.
- Planned check: a partial Mantel that also controls for A/B compartment and Alu/L1 density of each PHR.

## 1. The question

The paper reports that chromosome ends whose PHRs are more similar in sequence are closer in the nucleus. The test is a Mantel test between arm similarity (Jaccard) and arm contacts. At 50 kb the Mantel is 0.657 for HG002 Hi-C, 0.656 for CHM13 Hi-C, 0.486 for HG002 Pore-C and 0.308 for HG002 CiFi.

The referees ask two things.

- R1-M4 and R3-M3: the correlation could be a mapping artefact. A read from one PHR can be placed on the similar PHR of another chromosome, and such errors create false contacts exactly between the most similar ends. They ask for analyses with uniquely mapped reads and for simulations.
- R1-M5: is the effect specific to PHRs, or does it hold for any pair of similar segmental duplications?

## 2. What the paper's pipelines do

- Hi-C (HiC-Pro 3.0.0, `MIN_MAPQ = 0`, `RM_MULTI = 0`, Bowtie2 in local mode) keeps multi-mapping reads. Bowtie2 gives them MAPQ 0 or 1 and places each at one of its equally good positions at random.
- Pore-C and CiFi keep only uniquely mapped reads. `pairtools parse2` 1.1.3 has `--min-mapq 1` by default, and our commands do not change it.
- The Methods (lines 1062-1069) say that we keep multi-mapping reads for all three assays. This is true only for Hi-C. A correction is proposed in `clean28_paper_edits.md`.
- The paper's Python environment (porec/1.0) had lost compiled modules. We rebuilt it from the exact package list, and the rebuilt environment reproduces the paper's tables byte for byte.

**Effect on the paper and the rebuttal.** Methods lines 1086-1095 of `submission/paper.tex` say that we keep multi-mapping reads in Hi-C, Pore-C and CiFi. This must change: Pore-C and CiFi keep only uniquely mapped reads (proposed text in `clean28_paper_edits.md`, section "Altre correzioni"). The rebuttal should say we corrected the Methods. All numbers in the paper stay valid, because the reproduction is byte for byte.

## 3. Hi-C with a mapping-quality filter

We rebuilt the Hi-C matrices keeping only pairs with MAPQ >= 1 or >= 2 on both reads. With Bowtie2 here, MAPQ >= 2 means uniquely mapped.

| | Pairs kept, MAPQ >= 1 | Pairs kept, MAPQ >= 2 | Mantel, all reads | Mantel, MAPQ >= 1 | Mantel, MAPQ >= 2 |
|---|---|---|---|---|---|
| HG002, 50 kb | 54.7% | 7.48% | 0.657 | 0.629 | 0.487 |
| HG002, 20 kb | | | 0.648 | 0.615 | 0.460 |
| CHM13, 50 kb | 97.1% | 87.07% | 0.656 | 0.636 | -0.023 (p 0.34) |
| CHM13, 20 kb | | | 0.721 | 0.717 | 0.021 (p 0.36) |

- HG002 keeps only 7.48% of pairs at MAPQ >= 2 genome-wide. The reference is diploid and the maternal and paternal copies are almost identical, so almost every read maps equally well to both.
- The CHM13 MAPQ >= 2 result is a loss of data, not a loss of signal. CHM13 PHRs are so similar across chromosomes that almost no read inside them is unique. For example, raw cis contacts per million drop from 57.7 to 4.1 in the chr22 p PHR and from 62.4 to 9.0 in the chr15 p PHR. Cooler balancing then masks these bins as too sparse. 24 of 42 CHM13 PHR loci lose every balanced bin, and the paper's statistic sees only 18 loci (152 of 835 pairs).
- The masked loci are not selected by similarity. Of the 84 most similar pairs (top 10% of Jaccard), 72 are lost (86%), against 683 of 835 pairs overall (82%). The mean Jaccard is 0.061 for the pairs lost and 0.050 for the pairs kept. (Jaccard values are explained in section 4.)
- On raw contact densities, similarity still follows contact at CHM13 MAPQ >= 2 (arm-level Spearman rho 0.438, from 3,327 contacts between PHRs).
- In HG002 the MAPQ >= 2 filter lowers coverage everywhere, so PHR bins are not outliers, keep their weights, and the Mantel stays at 0.487.

We confirmed this by rebalancing the MAPQ >= 2 matrices without cooler's low-coverage filter (`cooler balance --mad-max 0`) and rerunning the paper's statistics. With the default filters we recover the numbers above exactly (control).

| MAPQ >= 2 matrix | PHR windows with a balanced bin (50 kb) | Mantel 50 kb | Mantel 20 kb |
|---|---|---|---|
| CHM13, default filters | 19 of 38 | -0.023 (p 0.34) | 0.021 (p 0.36) |
| CHM13, `--mad-max 0` | 38 of 38 | 0.503 (p < 0.0001) | 0.519 (p < 0.0001) |
| CHM13, no filter | 38 of 38 | 0.503 (p < 0.0001) | 0.519 (p < 0.0001) |
| HG002, default filters | 77 of 77 | 0.487 | 0.460 |
| HG002, `--mad-max 0` | 77 of 77 | 0.487 | 0.460 |

Balancing itself is not the problem for the paper's analysis, which keeps all reads: there PHR bins have normal coverage and balancing corrects coverage biases as intended. The problem appears only when a filter removes most reads inside PHRs. Then cooler's default bin filters treat PHR bins as missing data, and the test can no longer see the regions it is about. Any unique-read analysis of PHRs needs either raw densities or a balancing that keeps PHR bins.

**Effect on the paper and the rebuttal.** This answers the R1-M4 request for unique reads in Hi-C: with MAPQ >= 2 the Mantel is 0.487 in HG002 and, once PHR bins are not masked, 0.503 in CHM13. For the paper, a sentence or an Extended Data table row with these values, and a Methods sentence that unique-read matrices need balancing that keeps PHR bins (`--mad-max 0`). The current paper does not report any MAPQ-filtered analysis.

## 4. Matched control: non-subtelomeric segmental duplications (R1-M5)

How we chose the controls.

1. We started from the SEDEF segmental-duplication tables of CHM13 and HG002 v1.1. Each row is a pair of copies, with identity and aligned length. We kept the pairs whose two copies lie on different chromosomes, as for PHRs.
2. We merged the copies on each chromosome into loci and described each pair of loci by three numbers: identity (weighted by aligned length), total aligned length, and copies (the mean number of other chromosomes that the two loci share duplications with).
3. A PHR pair has both loci overlapping a PHR. CHM13 has 347 PHR pairs and HG002 has 734.
4. A control candidate has both loci at least 1 Mb from either chromosome end.
5. For each PHR pair we took up to 3 candidates closest in identity, log length and log copies, each used once, within 0.5 standard deviations (caliper). 158 of the 347 CHM13 PHR pairs found a match, giving 426 controls (HG002 1,069 controls). The 189 unmatched CHM13 PHR pairs are the most identical and longest (mean identity 0.972), and no duplication away from the ends is as similar and as long.
6. The matched PHR pairs and the controls are close. In CHM13 the mean identity is 0.954 for matched PHR pairs and 0.951 for controls, and the mean log10 length is 3.99 and 3.94.

How we measured similarity and contact.

- We extracted the sequences of all PHR loci and control loci (CHM13 240 loci, HG002 537 loci), built one new pggb graph per genome with the paper's call (`pggb -p 95`) and computed the Jaccard of every pair of loci with `odgi similarity`.
- For contact we used the paper's per-pair function (balanced contact over the two regions divided by the number of valid bin pairs). For each set we computed Spearman rho between Jaccard and contact over all pairs of loci on different chromosomes, with 1,000 bootstrap resamples of loci for the 95% intervals.

A note on the Jaccard values. They are similarities, not distances (`odgi similarity`, column `jaccard.similarity`): the base pairs two loci share in the graph divided by the base pairs of their union. A PHR locus shares a lot with a few partner loci and little or nothing with the rest. For example, the chr1 p PHR (210 kb) has Jaccard 0.519 with the chr6 q PHR and 0.267 with the chr9 q PHR. Across all 835 pairs of CHM13 PHR loci on different chromosomes, 330 share nothing, so the median Jaccard is low (0.0060 among the 683 pairs lost at MAPQ >= 2, 0.0063 among the 152 kept) even though partner pairs are highly similar. Over all 57,360 ordered pairs of loci in the CHM13 graph (PHR and control loci), the 90th percentile is 0 and the 99th is 0.213.

Results at 50 kb unless stated.

| Matrix | PHR rho | Control rho | PHR minus control (95% CI) |
|---|---|---|---|
| Hi-C HG002, all reads | 0.488 | 0.492 | -0.004 (-0.119 to 0.118) |
| Hi-C HG002, MAPQ >= 1 | 0.485 | 0.417 | 0.068 (-0.048 to 0.188) |
| Hi-C HG002, MAPQ >= 2 | 0.359 | 0.249 | 0.110 (-0.007 to 0.224) |
| Hi-C HG002, MAPQ >= 2, 20 kb | 0.362 | 0.232 | 0.130 (0.003 to 0.247) |
| Hi-C CHM13, all reads | 0.469 | 0.539 | -0.070 (-0.247 to 0.120) |
| Hi-C CHM13, MAPQ >= 1 | 0.446 | 0.514 | -0.068 (-0.245 to 0.124) |
| Hi-C CHM13, MAPQ >= 2 | 0.138 (152 pairs) | 0.416 | -0.279 (-0.625 to 0.018) |
| Hi-C CHM13, MAPQ >= 2, 20 kb | -0.009 (478 pairs) | 0.393 | -0.402 (-0.578 to -0.214) |
| Hi-C CHM13, MAPQ >= 2, rebalanced `--mad-max 0` | 0.490 (875 pairs) | 0.401 | 0.090 (-0.095 to 0.234) |
| Hi-C CHM13, MAPQ >= 2, rebalanced, 20 kb | 0.507 | 0.416 | 0.091 (-0.101 to 0.247) |
| Pore-C HG002 (unique reads) | 0.420 | 0.202 | 0.218 (0.119 to 0.311) |
| CiFi HG002 (unique reads) | 0.191 | 0.071 | 0.120 (0.032 to 0.213) |
| CiFi HG002, multi-mapping reads kept | 0.335 | 0.180 | 0.155 (0.037 to 0.273) |

Many pairs of loci share no sequence in the graph (Jaccard 0). For example, 2,120 of 3,514 PHR pairs and 14,499 of 43,334 control pairs share sequence in HG002 Pore-C. The overall rho mixes two questions, whether two loci share sequence and how much they share. Restricting to pairs that share sequence (Jaccard > 0) asks only the second one, whether more similar loci are closer.

| Matrix, Jaccard > 0 only | PHR rho | Control rho |
|---|---|---|
| Pore-C HG002 | 0.365 | -0.005 |
| CiFi HG002 | 0.168 | -0.056 |
| CiFi HG002, multi-mapping reads kept | 0.436 | -0.053 |
| Hi-C HG002 | 0.622 | 0.486 |

- In Hi-C with all reads or MAPQ >= 1, PHRs behave like any segmental duplication (differences within the interval).
- In HG002 Hi-C with unique reads (MAPQ >= 2), PHRs lie above the controls (significant at 20 kb). In CHM13 with unique reads and default balancing, PHRs lie below the controls, but half of the CHM13 PHR bins are masked there (section 3). With the low-coverage filter off, all 875 pairs remain and PHRs lie above the controls (0.490 against 0.401), within the interval.
- In Pore-C and CiFi, PHRs lie above the controls. Among pairs that share sequence, more similar PHRs are closer, and more similar control duplications are not.

Follow-up on the balance of the matching (note `response/notes/matched_sd_specificity_result.md`). The standardized mean differences quoted there compare the controls with all PHR pairs. The fair comparison is with the PHR pairs that found a control. For HG002 at the paper's caliper (0.5) they are -0.113 (identity), -0.020 (log length) and -0.067 (log copies), and at caliper 0.25 -0.057, -0.018 and 0.004, all below 0.1 in absolute value, with 215 PHR pairs and 551 controls. For CHM13 no caliper balances copies with enough pairs (caliper 0.25: -0.131 with 85 pairs, caliper 0.1: 13 pairs). We also recomputed rho for the PHR loci of the matched pairs only. In HG002 the Pore-C and CiFi contrast stays positive with the interval above zero at both calipers and both resolutions (Pore-C +0.227 to +0.235 at caliper 0.25, CiFi +0.131 to +0.154, CiFi with multi-mapping reads +0.187 to +0.250), and Hi-C stays null (+0.022 at 20 kb, +0.049 at 50 kb, caliper 0.25). All values are in `similarity_contact_numbers.md`, section "Matched duplication control: balance and PHR loci of matched pairs only". Decision (2026-11-28): the specificity claim rests on HG002 Pore-C and CiFi with caliper 0.25, and CHM13 Hi-C is reported with the paper's caliper, stating that its copies are not balanced.

**Effect on the paper and the rebuttal.** This is the R1-M5 answer, and it changes the planned one. `response/POINT_BY_POINT.md` (row R1-M5) plans to report whether the subtelomeric rho exceeds the all-duplication value. In Hi-C it does not (0.488 against 0.492 in HG002). In Pore-C and CiFi it does (0.420 against 0.202, 0.191 against 0.071). The rebuttal should report both and explain the Hi-C result with sections 6-8 (multi-mapping makes any similar duplication pair look close in Hi-C). For the paper: a Results sentence, a Methods paragraph (SEDEF matching, new pggb graph, per-pair rho, bootstrap) and an Extended Data table.

## 5. Confounders (R3-M3)

We repeated the Mantel test controlling for arm type, acrocentric p arms, X/Y arms, PHR length, chromosome size and contact propensity (partial Mantel). It stays at 0.624 for HG002 Hi-C, 0.676 for CHM13 Hi-C, 0.393 for Pore-C and 0.281 for CiFi, all with p 0.0001. It stays between 0.26 and 0.81 within same-type pairs, within p-q pairs and without acrocentric p and X/Y arms (`scripts/hic/contact_controls_r3m3.*`).

We added covariates that answer the question whether homotypic Alu/L1 clustering or the A/B compartment explains the correlation, and report one partial Mantel for all four matrices (`similarity_contact_numbers.md`, section "Partial Mantel with A/B compartment and Alu/L1"). The compartment of each end is the first Hi-C eigenvector at 100 kb over its end domain, oriented by GC. Alu and L1 of each arm are the median, over the terminal 500 kb windows of 12 individuals (24 haplotypes), of the fraction covered by RepeatMasker Alu or L1, so that both genomes use one source. Each covariate enters as pair sum and absolute difference, on top of the covariates of the paper (arm type, acrocentric and X/Y arms, PHR length, chromosome size, contact propensity). The partial Mantel stays significant in all four matrices (p 0.0001, 803 pairs in HG002 and 652 in CHM13). Without the new covariates the pipeline reproduces the committed table exactly.

| matrix | partial Mantel, paper covariates | with compartment and Alu/L1 |
|---|---|---|
| HG002 Hi-C | 0.624 | 0.619 |
| CHM13 Hi-C | 0.676 | 0.684 |
| HG002 Pore-C | 0.393 | 0.370 |
| HG002 CiFi | 0.281 | 0.260 |

Caveats. The RepeatMasker file of HG002 cannot be used for L1: its L1 hits are about 6 kb long and overlap each other (17 rows, 113,496 bp in a 70,000 bp window of chr10 p), and its per-arm L1 fraction disagrees with CHM13 (Spearman 0.224, Alu 0.904). A first version of this table used it and gave 0.586, 0.371 and 0.230 for HG002 Hi-C, Pore-C and CiFi, so those values are wrong and replaced. The compartment orientation is weak on some chromosomes (correlation of the eigenvector with GC: chr4 0.155, chr15 -0.099).

A related test by Erik, `response/notes/repeat_confound_partial_mantel.md`, uses HG002 Hi-C only (456 arm pairs, Alu and L1 of HG00232 hap1, partial Mantel 0.756-0.758 against 0.754). It reaches the same conclusion. HG00232 lacks windows for chr13 p, chr21 p and chrY, so it cannot cover all 41 arms. For the paper we report only the test above, which covers four matrices and all arms.

**Effect on the paper and the rebuttal.** Already part of the R3-M3 answer (`scripts/hic/contact_controls_r3m3.*`). Adding compartment and Alu/L1 lowers the partial Mantel by 0.005 to 0.023 in three matrices and raises it by 0.008 in CHM13 Hi-C, so the similarity-contact association is not explained by compartment or by Alu/L1 content. For the paper: one partial Mantel (Methods sentence and an Extended Data table with the four matrices). It also answers the Alu/L1 framing of the literature (`paper_prep/lit_review/topic_15_repeat_clustering_3d.md`).

## 6. Null simulations

We simulated reads that all come from one chromosome end, so every contact between two different ends is a mapping error, and we ran them through the paper's pipelines (HiC-Pro for Hi-C, the paper's pore-c-py and pairtools chain for Pore-C and CiFi).

We ran two versions.

- Clean reads: Hi-C read pairs of 250 bp (HG002) or 150 bp (CHM13, as the real reads) with 0.2% substitutions; Pore-C and CiFi concatemers of real NlaIII or DpnII fragments (4 per read on average) with 1% (Pore-C) or 0.1% (CiFi) errors.
- Realistic reads: each simulated Hi-C read takes the profile of a random real read of the same mate (length, base qualities, mismatch positions, 5' soft clip filled with random bases, 3' soft clip filled with sequence of the partner locus, as when a read runs through a ligation junction). Each simulated Pore-C read takes the substitution, insertion and deletion rates of a random real read, and each monomer the soft-clipped fractions of a random real monomer. We sampled the profiles along the whole of every input file (every 3,000th Hi-C read in HG002, every 1,500th in CHM13, every 2,000th Pore-C read), because the first reads of a file are not representative: in CHM13 R1, reads 1-100,000 carry 1.96% and 1.92% mismatches against 1.02% and 0.84% for reads 100,001-200,000.

Real against simulated reads, mapped with the paper's options (Hi-C: Bowtie2 local mode as in HiC-Pro; Pore-C: minimap2 map-ont; all primary alignments):

| | Mismatches per aligned base | Soft-clipped bases | Reads with 0 mismatches |
|---|---|---|---|
| HG002 Hi-C R1, real (whole files) | 1.15% | 27.1% | 57.1% |
| HG002 Hi-C R1, realistic simulation | 1.17% | 25.0% | 55.4% |
| HG002 Hi-C R1, clean simulation | 0.20% | 0.01% | 60.8% |
| HG002 Hi-C R2, real / realistic | 2.22% / 2.00% | 28.2% / 25.9% | 43.7% / 46.6% |
| CHM13 Hi-C R1, real / realistic | 0.78% / 0.79% | 11.3% / 10.8% | 73.4% / 72.8% |
| CHM13 Hi-C R2, real / realistic | 1.95% / 1.94% | 12.7% / 12.2% | 46.9% / 46.4% |
| Pore-C monomers, real / realistic / clean (edit distance) | 1.94% / 1.69% / 0.99% | 7.1% / 2.4% / 0.4% | |
| CiFi monomers, real / clean (edit distance) | 0.088% / 0.099% | 0.23% / 0.14% | |

The realistic Hi-C simulations match the real reads. The realistic Pore-C simulation matches the edit distance but soft-clips less (2.4% against 7.1%). The clean CiFi simulation already matches the real CiFi reads, so we kept it.

Fraction of contact sides placed in the PHR of another arm:

| Simulation | All reads, clean | All reads, realistic | Unique reads, clean | Unique reads, realistic |
|---|---|---|---|---|
| Hi-C HG002 | 19.4% | 22.2% | 0.094% (MAPQ >= 2) | 1.83% |
| Hi-C CHM13 | 14.7% | 15.6% | 0.012% (MAPQ >= 2) | 0.22% |
| Pore-C (all = `--min-mapq 0`, unique = paper's `--min-mapq 1`) | 15.9% | 14.2% | 0.24% | 2.96% |
| CiFi | 11.4% | | 0.17% | |

With realistic reads, the fraction of pairs that pass MAPQ >= 1 and >= 2 in HG002 (58.5% and 7.2%) is close to the real genome-wide fractions (54.7% and 7.48%); with clean reads almost every pair passed MAPQ >= 1. In HG002 Hi-C, the error rate of each pair of ends follows their similarity (Spearman rho 0.774 over 2,830 pairs, clean simulation).

The paper's Mantel on the simulated matrices (50 kb):

| Assay | Null, clean | Null, realistic | Real data |
|---|---|---|---|
| Hi-C HG002 | 0.755 | 0.815 | 0.657 |
| Hi-C CHM13 | 0.781 | 0.783 | 0.656 |
| Pore-C, unique reads | 0.580 | 0.643 | 0.486 |
| CiFi, unique reads | 0.334 | | 0.308 |

The null Mantel is as high as the real one even with few errors. In the simulation those errors are the only contacts between ends, and they all follow similarity. The Mantel test uses only the ranking, not the number of contacts, so on its own it cannot separate errors from biology. We therefore counted.

**Effect on the paper and the rebuttal.** This contradicts the paper's current argument. Results lines 344-353 and Methods lines 1130-1133 say that misplacement of multi-mapping reads attenuates contacts symmetrically, biases rho and B/W towards the null, makes the PHR-window enrichment a lower bound, and that an artefact would predict PHR below flank. The simulations show the opposite: errors alone, with no true contact between ends, give a Mantel of 0.755-0.815 in Hi-C and 0.643 in Pore-C, because a read from one PHR lands on the most similar PHRs, not at random. These sentences must be removed, and the flank-ordering argument (PHR 0.657 above flank 0.520) no longer rules out the artefact. The rebuttal must not use the dilution argument planned in `response/POINT_BY_POINT.md` (section R1-M4 / R3-M3 / R3-M4, lines 129-135). The rebuttal can state that we simulated reads at the read level as R1-M4 asked, and that the Mantel alone cannot separate errors from proximity.

## 7. Calibration on depth

For each end we measured how much deeper the real data are than the simulation (real over simulated raw contacts inside its PHR window). We scaled the simulated false contacts to that depth and obtained the false contacts expected in the real data, with a lower and an upper bound (the error can come from either end of a pair). We compared them with the contacts observed between the same PHRs, on different chromosomes. rho is the arm-level Spearman rho between similarity and contact density, before and after removing the upper bound of expected false contacts.

| Assay | Observed contacts between PHRs | Explained by errors, clean | Explained by errors, realistic | rho before | rho after, clean | rho after, realistic |
|---|---|---|---|---|---|---|
| Hi-C HG002 | 339,856 | 30.0-39.4% | 45.8-55.7% | 0.758 | 0.721 | 0.708 |
| Hi-C HG002, MAPQ >= 1 | 166,352 | 35.1-45.0% | 44.2-53.9% | 0.732 | 0.697 | 0.688 |
| Hi-C HG002, MAPQ >= 2 | 6,426 | 0.65-1.04% | 14.4-22.0% | 0.325 | 0.323 | 0.291 |
| Hi-C CHM13 | 209,864 | 49.8-75.3% | 58.9-85.9% | 0.780 | 0.584 | 0.520 |
| Hi-C CHM13, MAPQ >= 1 | 160,340 | 56.2-84.4% | 59.4-87.5% | 0.765 | 0.504 | 0.490 |
| Hi-C CHM13, MAPQ >= 2 | 3,327 | 0.86-1.42% | 17.0-28.5% | 0.438 | 0.433 | 0.341 |
| Pore-C (paper) | 8,039 | 3.2-8.1% | 9.0-82.0% | 0.450 | 0.440 | 0.396 |
| CiFi (paper) | 942 | 2.8-7.9% | | 0.308 | 0.300 | |
| CiFi, multi-mapping reads kept | 86,218 | 34.8-45.0% | | 0.545 | 0.517 | |

**Effect on the paper and the rebuttal.** This is the quantitative answer to R1-M4 and R3-M3: how much of the contact between PHRs mapping errors can explain. For the paper, a Results paragraph that replaces the lower-bound argument, a Methods subsection (simulation, error profiles, depth scaling) and an Extended Data table with this table. The Discussion should state that Hi-C contact between PHRs is inflated by mapping errors.

## 8. The paper's Mantel on matrices without the expected false contacts

We subtracted the upper bound of expected false contacts from each real matrix, pixel by pixel, at the resolution of each statistic. We then balanced it as in the paper and ran the paper's script. Two controls passed.

- With the simulation in place of the real data, the subtraction removes all 488,882 false contacts and leaves none between different ends.
- With nothing subtracted, the pipeline reproduces the paper's CiFi tables byte for byte at 50 and 20 kb.

| Assay | Mantel 50 kb: paper / cleaned, clean sim / cleaned, realistic sim | Mantel 20 kb: paper / clean sim / realistic sim | Expected false contacts removed at 50 kb, realistic |
|---|---|---|---|
| Hi-C HG002 | 0.657 / 0.632 / 0.404 | 0.648 / 0.587 / 0.574 | 416,080 of 467,791 (88.9%) |
| Hi-C HG002, MAPQ >= 1 | 0.629 / 0.575 / 0.495 | 0.615 / 0.560 / 0.567 | 195,069 of 225,690 (86.4%) |
| Hi-C CHM13 | 0.656 / 0.563 / 0.468 | 0.721 / 0.684 / 0.661 | 249,874 of 305,088 (81.9%) |
| Hi-C CHM13, MAPQ >= 1 | 0.636 / 0.430 / 0.407 | 0.717 / 0.663 / 0.654 | 191,506 of 236,964 (80.8%) |
| Pore-C | 0.486 / 0.482 / 0.479 | 0.476 / 0.475 / 0.473 | 2,826 of 13,255 (21.3%) |
| CiFi | 0.308 / 0.308 / | 0.321 / 0.321 / | (clean: 38 of 125) |
| CiFi, multi-mapping reads kept | 0.440 / 0.427 / | 0.512 / 0.502 / | (clean: 104,692 of 116,735) |

All Mantel tests keep p < 0.0001 (10,000 permutations). The expected false contacts that cannot be removed fall on pixels where the real matrix has fewer contacts than the simulation predicts, so there the subtraction removes every real contact. In Pore-C this is most of the expected artefact (10,429 of 13,255 contacts at 50 kb).

**Effect on the paper and the rebuttal.** This is the main new evidence for the paper's claim that similarity tracks proximity: after removing the expected errors the paper's own statistics stay significant (Mantel 0.40-0.66 in Hi-C, 0.47-0.48 in Pore-C, p < 0.0001). For the paper: report the cleaned Mantel next to the original one (Results, Extended Data Fig. 1 or a table), and keep Fig. 4A (Pore-C, unique reads) with the note that errors explain 9.0-82.0% of its PHR contacts. For the rebuttal: the core reply to R1-M4, R3-M3 and R3-M4.

## 9. Reruns with multi-mapping reads

We reprocessed CiFi from raw reads with two `parse2` branches on the same alignments.

- The paper's branch (`--min-mapq 1`) reproduces the published matrix exactly (18,028,298 of 18,028,298 pixels, 35,560,326 contacts) and the published statistics byte for byte.
- The `--min-mapq 0` branch keeps 240,300,440 pairs (6.76 times more). The Mantel rises from 0.308 to 0.440 at 50 kb and stays at 0.427 after removing the expected false contacts.

We did the same for Pore-C (both flow cells, `pore-c-py digest --quiet`, two `parse2` branches on the same alignments). The first Pore-C run failed after 17 h 43 min because `pore-c-py digest` wrote one warning per monomer and moosefs kept only the first 28.9 GB of a 113 GB log. The second run with `--quiet` (identical records, checked with samtools view) finished in 1 day 13 h 55 min.

- The paper's branch (`--min-mapq 1`) reproduces the published matrix exactly (140,117,341 of 140,117,341 pixels, 286,293,292 contacts).
- The `--min-mapq 0` branch keeps 4,615,979,831 pairs after deduplication (16.12 times more). The Mantel rises from 0.486 to 0.567 at 50 kb and from 0.476 to 0.691 at 20 kb. After removing the expected false contacts it is 0.546 at 50 kb and 0.684 at 20 kb with the realistic simulation (0.548 and 0.685 with the clean one), p < 0.0001. The calibration attributes 20.7% to 40.8% of the 1,096,290 contacts between PHRs to errors (realistic simulation).
- As in CiFi, keeping the multi-mapping reads and removing the expected errors gives a stronger signal than filtering: the corrected Mantel of the multi-mapping Pore-C matrix (0.546 and 0.684) is above the unique-read value of the paper (0.486 and 0.476).

**Effect on the paper and the rebuttal.** Supports the Methods sentence that a mapping-quality filter removes the signal we analyze (CiFi: 942 contacts between PHRs with unique reads, 86,218 with multi-mapping reads), and shows that keeping multi-mapping reads and removing the expected errors gives a stronger test than filtering. Pore-C gives the same result (1,096,290 contacts between PHRs with multi-mapping reads, 8,039 with unique reads). For the rebuttal: the reply to the R1-M4 request for analyses restricted to unique reads.

## 10. What the checks say together

1. Mapping errors are real and large in Hi-C. With realistic reads they explain up to 56% of the contacts between PHRs in HG002 and up to 86% in CHM13 (150 bp reads, against 250 bp in HG002). This is why, in Hi-C with all reads, PHRs behave like the control duplications.
2. Unique reads are not free of errors. With realistic reads, 1.83% (HG002 Hi-C, MAPQ >= 2), 0.22% (CHM13) and 2.96% (Pore-C, as in the paper) of contact sides land in the PHR of another arm, and the calibration attributes 14.4-28.5% (Hi-C MAPQ >= 2) and 9.0-82.0% (Pore-C) of the contacts between PHRs to errors.
3. After removing the expected errors, the correlation remains. With the realistic simulations the cleaned Mantel is 0.40-0.66 in Hi-C and 0.47-0.48 in Pore-C, all p < 0.0001.
4. With unique reads only (Pore-C, CiFi), PHRs lie above matched non-subtelomeric duplications. Among pairs that share sequence, more similar PHRs are closer, and more similar control duplications are not.
5. A high null Mantel only shows that the Mantel alone is not evidence. The evidence is the counting (calibration) and the cleaned matrices.
6. Strict filters remove almost every read inside PHRs, and cooler's default balancing then masks the PHR bins (CHM13 MAPQ >= 2: 19 of 38 PHR windows). With PHR bins kept, the CHM13 unique-read Mantel is 0.503. Keeping multi-mapping reads and removing the expected errors gives more contacts and a stronger test (CiFi 0.427 against 0.308).

**Effect on the paper and the rebuttal.** The summary below lists every change.

## 11. Changes to the paper and the rebuttal

Paper (proposals only: `submission/paper.tex` is not edited here; line numbers refer to the current file).

| Where | Change | Evidence |
|---|---|---|
| Methods, lines 1086-1095 | Pore-C and CiFi matrices keep only uniquely mapped reads (pairtools parse2 default `--min-mapq 1`); only Hi-C keeps multi-mapping reads | section 2 |
| Results, lines 344-353, and Methods, lines 1130-1133 | Remove the claim that multi-mapping biases rho and B/W towards the null, that PHR enrichment is a lower bound, and that an artefact would put PHR below flank | sections 6-8 |
| Results, after line 343 | New paragraph: read-level null simulations, depth calibration (errors explain up to 56% of PHR contacts in HG002 Hi-C, 86% in CHM13, 9.0-82.0% in Pore-C), and the paper's Mantel after removing the expected errors (0.40-0.66 in Hi-C, 0.47-0.48 in Pore-C, p < 0.0001) | sections 6-8 |
| Results | One sentence on the matched duplication control (Pore-C and CiFi above controls, Hi-C equal) | section 4 |
| Results or Extended Data | Unique-read Hi-C: Mantel 0.487 (HG002) and 0.503 (CHM13 with PHR bins kept) | section 3 |
| Methods | New subsections: null simulations with real-read error profiles, calibration, artefact subtraction; matched duplication control; balancing for unique-read matrices | sections 3, 4, 6-8 |
| Extended Data | Tables of sections 4, 7 and 8 | sections 4, 7, 8 |
| Extended Data 1 caption (line 1363) and Methods (lines 1095-1096) | HG002 Hi-C uses all 2,830 PHR pairs, as Pore-C in Fig. 4A, instead of 2,413 (rho 0.617 instead of 0.616). Internal change log only, not in the rebuttal letter (decision 2026-11-28). The shipped table had a subset of unknown cause: the same script and inputs give 2,830 (`scripts/community_rerun/seqlevel_regression.sbatch`) | `similarity_contact_numbers.md`, section "Graph without the 28 ends" |
| Discussion | State that Hi-C contact between PHRs is inflated by mapping errors and that the conclusion rests on the error-corrected statistics and the unique-read assays | sections 7, 8, 10 |
| Fig. 4A | No change to the data; the legend or text can note the share of Pore-C PHR contacts explained by errors | section 7 |

Rebuttal (`response/POINT_BY_POINT.md`).

| Point | Planned answer now | Answer supported by these checks |
|---|---|---|
| R1-M4 (simulate reads, unique reads) | Flank control and dilution logic, "lower bound" (lines 129-135); "read-level simulation not done" (line 34) | Read-level simulations done for Hi-C, Pore-C and CiFi; errors inflate the Mantel rather than diluting it; calibration and cleaned Mantel; unique-read Hi-C (MAPQ >= 2) and CiFi rerun with multi-mapping reads |
| R3-M3 (random placement could create contacts) | Same as R1-M4 | Yes, it creates them, and we quantify them (section 7); the correlation survives their removal (section 8) |
| R3-M4 (B/W direction) | Dilution argument | The B/W argument cannot rest on symmetric dilution; report B/W on the cleaned matrices (HG002 Hi-C at 50 kb 0.026 after removing the expected errors of the realistic simulation, against 0.027 in the paper; within/between p < 0.0001) |
| R1-M5 (matched duplication control) | "report whether subtelomeric rho exceeds the all-SD value" (line 140) | Hi-C: no (PHR equal to controls); Pore-C and CiFi: yes, significantly; explained by mapping errors in Hi-C |
| R3-M3 (confounders) | Controls done, text to write | Partial Mantel 0.28-0.68, p 0.0001 (section 5) |
