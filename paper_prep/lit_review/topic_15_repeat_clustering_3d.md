# Topic 15. Repeat clustering, homology-driven proximity and Hi-C artefacts in repeats

## Why this topic

Reviewers asked whether the correlation we find between PHR sequence similarity and 3D contact frequency comes from multi-mapping reads.
A coauthor wants us to place the result next to the known clustering of Alu and L1 repeats in the nucleus.
We collected papers on four questions.
(1) Do repeat families cluster in 3D?
(2) Does sequence homology bring loci on different chromosomes together?
(3) Where do human subtelomeres and telomeres sit in the nucleus, in somatic cells and in meiosis?
(4) How do short-read Hi-C pipelines handle reads from repeats and segmental duplications, and what do long reads change?

We retrieved every paper below from PubMed in this session (search on 2026-11-28).
For each paper we give the citation, DOI, PMID, what the authors measured, the key numbers, the cells, and one sentence on how the paper bears on our claim.
"Full text" means we read the PMC full text including Methods and the description of the supplementary material.
"Abstract only" means PMC had no full text, so we read only the PubMed abstract.
We did not open the supplementary files themselves for any paper, only the description of them in the main text.
For Lee et al. 2016 and Linardopoulou et al. 2005 the PubMed tool returned an empty full-text field, so we read the main text from the public PMC article page.

## 1. Homotypic clustering of repeats and 3D compartments

### Lu2021
- **Citation.** Lu JY, Chang L, Li T, et al., Shen X. Homotypic clustering of L1 and B1/Alu repeats compartmentalizes the 3D genome. Cell Res 2021, 31(6), 613-630.
- **DOI** 10.1038/s41422-020-00466-6. **PMID** 33514913. **PMC** PMC8169921. Full text.
- **Cells.** Mouse ESCs (J1) and early embryos, FISH also in mouse NSC, NIH3T3, C2C12 and human HeLa, plus published Hi-C from 21 human tissues and cell lines.
- **What they measured.** The authors compared RepeatMasker L1 and B1/Alu density per 10 kb bin with Hi-C A/B compartments, called compartments from the log2(B1/L1) ratio, imaged L1-rich and B1-rich regions with DNA FISH and Oligopaint FISH, and repeated Hi-C after depleting L1 RNA with antisense oligos.
- **Key numbers.** "82% of B1-rich compartments and 77% of L1-rich compartments are overlapped with annotated A or B compartments, respectively."
- L1 and B1 content within a TAD showed "Pearson correlation coefficient <−0.75" across 2200 TADs in mESCs.
- After L1 RNA depletion, compartment strength fell to 2.6 to 2.8 from 3.5 to 3.7 in controls (P < 0.01).
- **Reads in repeats.** The authors processed Hi-C with HiC-Pro 2.7.7 and stated no MAPQ rule, and they counted repeats per bin, not contacts between repeat copies.
- **Trans contacts.** The authors showed L1-L1 and B1-B1 contacts between chromosomes 17 and 19 only as a figure (Supplementary Fig. S2h), with no number.
- **Their caveat.** "These results disfavor the notion that L1 or B1/Alu repeats are merely markers of large chromosomal segments with a different activity, although we cannot firmly exclude this possibility."
- **Supplement.** Figures S1 to S13 and Tables S1 to S5 (de novo compartments, FISH and Oligopaint probes, antisense oligos, Hi-C quality control).
- **Bearing on our claim.** Competes as an alternative explanation at the level of chromatin state, because L1/Alu clustering works on megabase blocks of the same repeat family, while our PHR pairs share specific near-identical copies, so we need to show that PHR similarity predicts contact beyond A/B compartment and repeat-family content.

### Lu2020
- **Citation.** Lu JY, Shao W, Chang L, et al., Shen X. Genomic repeats categorize genes with distinct functions for orchestrated regulation. Cell Rep 2020, 30(10), 3296-3311.e5.
- **DOI** 10.1016/j.celrep.2020.02.048. **PMID** 32160538. **PMC** PMC7195444. Full text.
- **Cells.** Mouse ESCs (CJ9, 46C), MEFs and human HEK293T.
- **What they measured.** The authors grouped genes by the repeats around them, mapped nucleolus-associated domains (NADs) by sequencing nucleolar DNA, mapped L1 RNA binding on DNA with ChIRP-seq, and depleted L1 RNA. They ran no Hi-C.
- **Key numbers.** LADs and NADs held "1.6- to 2.3-fold" more L1 than random regions (p < 3.8E-09).
- The authors found "24,666 L1-binding sites, of which 92.0% fall into L1 DNA loci."
- After L1 depletion, "43% versus 80% of cells" kept proper LAD/NAD localization.
- **Reads in repeats.** "Multiple alignments were allowed and we only reported the best alignments based MAPping Quality (MAPQ) values", with no cutoff given.
- **Supplement.** Tables S1 to S6 (genes in NADs/LADs, genes near L1 ChIRP peaks), GEO GSE103610 and GSE125766.
- **Bearing on our claim.** Background only, because the authors measured nuclear-body association and not contacts, but they give a mechanism (repeat RNA binding its own DNA) by which sequence content can place a locus in the nucleus.

### Hall2024
- **Citation.** Hall LL, Creamer KM, Byron M, Lawrence JB. Cytogenetic bands and sharp peaks of Alu underlie large-scale segmental regulation of nuclear genome architecture. Nucleus 2024, 15(1), 2400525.
- **DOI** 10.1080/19491034.2024.2400525. **PMID** 39377317. **PMC** PMC11469423. Full text.
- **Cells.** Human fibroblasts (growing and senescent), HT1080 with an XIST transgene on chr4, mouse/human hybrids with one human X.
- **What they measured.** The authors imaged L1, Alu and chromosome paints in the Barr body and in senescence-associated heterochromatin foci (SAHFs), and reanalysed published Hi-C of growing and senescent cells at 100 kb against G-band class and Alu/L1 percentage.
- **Key numbers.** The authors saw L1 enrichment in 94% of Barr bodies and Alu exclusion in 79% (SD 16).
- 100% of chr4 territories formed a large SAHF in senescent nuclei, while only about 50% of chr19 territories (Alu rich) showed even a small dense region.
- **Reads in repeats.** Bowtie to hg19 and HOMER, with no multi-mapping rule stated. The Hi-C analysis covered only contacts within chromosomes.
- **Their caveat.** "some additional property of dark G-band DNA, other than just L1-density, helps drive or allow for heterochromatin compartment formation."
- **Supplement.** Supplementary Figures 1 to 5 and a document with cell lines, probes and antibodies.
- **Bearing on our claim.** Competes as an alternative at the level of large band-scale blocks, and the authors' own caveat says repeat density alone does not explain the condensation, which leaves room for a sequence-specific signal like ours.

### Quinodoz2018
- **Citation.** Quinodoz SA, Ollikainen N, Tabak B, et al., Guttman M. Higher-order inter-chromosomal hubs shape 3D genome organization in the nucleus. Cell 2018, 174(3), 744-757.e24.
- **DOI** 10.1016/j.cell.2018.05.024. **PMID** 29887377. **PMC** PMC6548320. Full text.
- **Cells.** Female F1 hybrid mouse ESCs (129 x castaneus), male mouse ESCs, human GM12878, HEK293T for a human-mouse mixing control.
- **What they measured.** The authors developed SPRITE, a ligation-free method that barcodes all DNA in one crosslinked complex, and found two hubs of contacts between chromosomes, around the nucleolus and around nuclear speckles, which they checked with DNA FISH.
- **Key numbers.** "~99.8% of all SPRITE clusters contained only human or mouse reads, but not both."
- Co-occurrence at the same nucleolus by microscopy and co-occurrence in SPRITE clusters correlated with Pearson r = 0.99.
- The authors found ">1,200 SPRITE clusters" joining at least three regions on different chromosomes in the nucleolar hub.
- **Reads in repeats.** The authors removed reads with MAPQ below 10 or 30, reads with more than 2 mismatches, reads in RepeatMasker regions, and reads in non-unique regions from a 35 nt GATK mask.
- **Supplement.** Tables S1 to S6 (multi-region k-mers, hub region lists, read counts per filtering step, FISH probes), Movie S1, GEO GSE114242.
- **Bearing on our claim.** Supports the idea that contacts between chromosomes are structured and reproducible, and it shows the common practice of removing repeat reads, which hides exactly the near-identical copies that define PHRs.

## 2. Sequence homology and nuclear proximity of loci on different chromosomes

### AlHajAbed2019
- **Citation.** AlHaj Abed J, Erceg J, Goloborodko A, et al., Wu CT. Highly structured homolog pairing reflects functional organization of the Drosophila genome. Nat Commun 2019, 10(1), 4485.
- **DOI** 10.1038/s41467-019-12208-3. **PMID** 31582763. **PMC** PMC6776532. Full text.
- **Cells.** Drosophila melanogaster PnM, a male diploid hybrid cell line from a cross of DGRP lines 057 and 439.
- **What they measured.** The authors ran haplotype-resolved Hi-C, split read pairs into cis and trans-homolog contacts using SNVs, defined a pairing score in 4 kb bins, and knocked down pairing factors by RNAi.
- **Key numbers.** The authors found "~34% of the genome is loosely paired, and ~66% is tightly paired."
- Pairing score correlated with A compartments (Spearman 0.71, p < 1e-10) and with expression (Spearman 0.40).
- RNAi of pairing factors gave a "14.1–18.5% reduction of pairing as assayed by FISH."
- With at least one SNV per read side, "less than 0.4% of thom read pairs are expected to have resulted from read misassignment."
- The authors also detected trans-heterolog contacts that "include sub-telomeric clustering (e.g., 2R to 3R)."
- **Reads in repeats.** The authors kept pairs "that mapped uniquely to one of the two homologs" and noted that "the repetitive regions of the genome were not mapped by Hi-C."
- **Supplement.** Supplementary Tables 1 to 4 and 11 (SNV density, read counts per filter, transvection loci), Supplementary Fig. 2 (misassignment estimate).
- **Bearing on our claim.** Supports the idea that sequence identity along whole chromosomes can bring copies together in somatic nuclei, and the authors also saw subtelomeric clustering between non-homologous Drosophila chromosomes.

### Erceg2019
- **Citation.** Erceg J, AlHaj Abed J, Goloborodko A, et al., Wu CT. The genome-wide multi-layered architecture of chromosome pairing in early Drosophila embryos. Nat Commun 2019, 10(1), 4486.
- **DOI** 10.1038/s41467-019-12211-8. **PMID** 31582744. **PMC** PMC6776651. Full text.
- **Cells.** Drosophila F1 hybrid embryos at 2 to 4 h, and published haplotype-resolved Hi-C of mouse gametes and preimplantation embryos.
- **What they measured.** The authors built Ohm, a method that estimates the rate of homolog misassignment from Hi-C byproducts (dangling ends) and corrects trans-homolog contact frequency for it, and they compared pairing with transcription and Zelda binding.
- **Key numbers.** The probability of homolog misassignment was 0.01% with at least 2 SNVs per read and about 0.17% with at least 1 SNV per read, and rose to 2.40% with a less accurate SNV set.
- After filtering, "homolog misassignment introduced less than 5% of erroneous trans-homolog contacts at separations above 1 kb."
- The authors warned that "even rare HM at a probability as low as ~10^−4 would generate enough false trans-homolog pairs to match the true signal" at short distances.
- In mouse, the authors used haploid gametes as negative controls and "observed no conclusive signal for trans-homolog contacts."
- **Their caveat.** The authors "did not analyze the effect of insertions, deletions and duplications" and excluded repeats.
- **Supplement.** Supplementary Note 1, Tables 1 to 3, Fig. 4 (P(s) at 1, 2 and 3 SNVs per read), Figs. 8 to 10 and Data 1 (mouse).
- **Bearing on our claim.** Methodological model for our rebuttal, because the authors estimated read-assignment error from the data and subtracted it, as we do with our null simulations, and they showed that a small assignment error can match a true signal.

### Lee2016
- **Citation.** Lee CS, Wang RW, Chang HH, Capurso D, Segal MR, Haber JE. Chromosome position determines the success of double-strand break repair. Proc Natl Acad Sci U S A 2016, 113(2), E146-E154.
- **DOI** 10.1073/pnas.1523660113. **PMID** 26715752. **PMC** PMC4720327. Full text (main text from the PMC article page).
- **Cells.** Saccharomyces cerevisiae.
- **What they measured.** The authors induced one double-strand break and placed a 2 kb donor at 24 sites chosen from Hi-C data, then measured repair by viability and by competition with a reference donor.
- **Key numbers.** Viability against Hi-C contact frequency gave r = 0.85 (P = 1e-4), and the competition assay gave r = 0.79 (P = 2.3e-3).
- With a second break site on Chr 2, the correlation was r = 0.89 (P = 7.6e-3).
- Viability for donors on other chromosomes ranged from 1% to 51%.
- Doubling donor homology from 1 kb to 2 kb raised viability, and longer homology gave no further gain.
- **Supplement.** Table S1 (correlations for other window sizes and reconstructions), Table S2, Fig. S4.
- **Bearing on our claim.** Supports the causal direction from proximity to exchange, because Hi-C contact predicts ectopic recombination, so loci in contact are the loci that exchange sequence and become more similar.

### Agmon2013
- **Citation.** Agmon N, Liefshitz B, Zimmer C, Fabre E, Kupiec M. Effect of nuclear architecture on the efficiency of double-strand break repair. Nat Cell Biol 2013, 15(6), 694-699.
- **DOI** 10.1038/ncb2745. **PMID** 23644470. Abstract only.
- **Cells.** Saccharomyces cerevisiae.
- **What they measured.** The authors measured recombination between loci whose nuclear territories overlap or are far apart, and tested the effect of tethering telomeres and centromeres.
- **Key result.** Loci whose territories overlap recombine more often than distant loci, and tethering of telomeres and centromeres lowers recombination between distant loci. The abstract gives no numbers.
- **Bearing on our claim.** Supports proximity as a driver of non-allelic recombination, and adds that telomere tethering shapes which ends can exchange.

### Linardopoulou2005
- **Citation.** Linardopoulou EV, Williams EM, Fan Y, Friedman C, Young JM, Trask BJ. Human subtelomeres are hot spots of interchromosomal recombination and segmental duplication. Nature 2005, 437(7055), 94-100.
- **DOI** 10.1038/nature04029. **PMID** 16136133. **PMC** PMC1368961. Full text (main text from the PMC author manuscript page).
- **Cells.** Human finished subtelomeric clones (33 subtelomeres including 3 allelic pairs), a monochromosomal hybrid panel, FISH on cells of 3 people and on chimpanzee, gorilla and orangutan lines.
- **What they measured.** The authors built a map of segmental duplications shared between subtelomeres, classified duplication junctions as NHEJ or NAHR at base resolution, and looked for gene conversion.
- **Key numbers.** The authors found 41 homology blocks larger than 3 kb in 2 to 18 copies (average 5) with 88% to 99.9% identity.
- They estimated that 49% (1.13 Mb) of known subtelomeric sequence arose after the human-chimpanzee split.
- About 1 Mb (40%) of known subtelomeric sequence had a paralog at 99.5% identity or more.
- At 49 of 53 junctions (92%) the authors inferred NHEJ, and at 4 (8%) repeat-mediated NAHR.
- **Nuclear proximity.** The authors did not measure it, and only proposed that "Telomere clustering in meiotic cells might favor exchange of chromosome ends during DSB healing."
- **Supplement.** Supplementary Methods, Figs. S1 to S8, Tables S1 to S11 (contigs, block identities, breakpoint mechanisms, GeneConv, FISH sites, rates).
- **Bearing on our claim.** Supports the exchange half of our model and states the proximity hypothesis we test, without a contact measurement.

### Genutis2025
- **Citation.** Genutis LK, Villanueva P, Graze RM, AlHaj Abed J, McIntyre LM, Nuzhdin SV. Haplotype-resolved chromatin conformation data reveals relationship between transposable elements and chromosomal pairing. Genome Biol Evol 2025, 17(12), evaf222.
- **DOI** 10.1093/gbe/evaf222. **PMID** 41293827. **PMC** PMC12696580. Full text.
- **Cells.** Reanalysis of Drosophila PnM Hi-C, mouse preimplantation embryos (C57BL/6N x PWK/PhJ), and a yeast hybrid.
- **What they measured.** The authors called TE insertions per parent and compared the pairing score of 4 kb windows with and without TEs.
- **Key numbers.** Windows with TEs paired more loosely, with 24 TE families below TE-free windows, the strongest Baggins1 (P = 7.54e-37).
- In mouse, 509 of 810 maternal TE windows had lower pairing (binomial estimate 0.63, P = 2.61e-13) and 447 paternal windows (estimate 0.55, P = 3.51e-3).
- In yeast the authors found no relationship, because every 32 kb window held a TE.
- The main text gives no effect size in pairing-score units for Drosophila.
- **Supplement.** Figs. S1 and S2 and Tables S1 to S3, code on GitHub.
- **Bearing on our claim.** Supports the idea that local sequence differences between homologs change how tightly they pair, which fits a model where sequence identity matters for proximity.

## 3. Subtelomere and telomere positioning in human somatic cells and in meiosis

### Scherthan1996
- **Citation.** Scherthan H, Weich S, Schwegler H, Heyting C, Härle M, Cremer T. Centromere and telomere movements during early meiotic prophase of mouse and man are associated with the onset of chromosome pairing. J Cell Biol 1996, 134(5), 1109-1125.
- **DOI** 10.1083/jcb.134.5.1109. **PMID** 8794855. **PMC** PMC2120985. Full text.
- **Cells.** Mouse (BALB/c, adult and prepubertal) and human testis sections.
- **What they measured.** The authors used FISH for telomeres, centromeres and single chromosomes with synaptonemal complex immunostaining to stage the movement of chromosome ends and the start of pairing.
- **Key numbers.** In prepubertal mouse testis, "5 out of 32 tubuli investigated contained 2-5 cells that exhibited a full bouquet stage."
- In adult mouse, the authors saw full bouquets in 2 of 154 zygotene cells, and fully polarized nuclei in fewer than 1% of cells at the late-preleptotene to zygotene transition.
- In human spermatogonia, 82% of 96 nuclei showed separate homolog signals (no premeiotic pairing).
- Human spermatocytes formed a bouquet with clustered peripheral telomeres, but the paper gives no frequency for human.
- **Supplement.** None mentioned.
- **Bearing on our claim.** Supports a time window in which all chromosome ends gather at one nuclear pole in human and mouse meiosis, where ends with shared sequence can meet.

### Zuo2021
- **Citation.** Zuo W, Chen G, Gao Z, et al., Lei M, Bian Q. Stage-resolved Hi-C analyses reveal meiotic chromosome organizational features influencing homolog alignment. Nat Commun 2021, 12(1), 5827.
- **DOI** 10.1038/s41467-021-26033-0. **PMID** 34625553. **PMC** PMC8501046. Full text.
- **Cells.** Mouse (C57BL/6) FACS-sorted testis cells from Sertoli cells to MII, plus Sun1 W151R mutant zygotene-like spermatocytes.
- **What they measured.** The authors ran in situ Hi-C with two replicates per stage and measured contacts between the 5 Mb ends of all 171 pairs of autosomes.
- **Key numbers.** Alignment between ends of different chromosomes extended over "~20% of chromosome length from either chromosome end in both leptotene and zygotene stages."
- End association peaked at zygotene and fell to the interphase level at pachytene and diplotene.
- "Only <5% of zygotene-stage spermatocytes exhibited obvious bouquet arrangement", so the authors concluded the signal is not only the bouquet.
- In the Sun1 mutant, the alignment tracts shortened to about 5% of chromosome length while contacts between the very tips increased.
- **Reads in repeats.** The authors mapped to mm10 and filtered with hiclib "as described previously", with no MAPQ value stated, and reported 200 to 500 million unique valid read pairs per stage.
- **Supplement.** Supplementary Figs. 1 to 20 and Tables 1 to 4 (purity, mapping statistics, end association across stages, Sun1 telomere anchoring).
- **Bearing on our claim.** Supports our mouse meiosis result by an independent group, with end-to-end contacts between non-homologous chromosomes strongest at zygotene and dependent on the LINC complex.

### Tam2004
- **Citation.** Tam R, Smith KP, Lawrence JB. The 4q subtelomere harboring the FSHD locus is specifically anchored with peripheral heterochromatin unlike most human telomeres. J Cell Biol 2004, 167(2), 269-279.
- **DOI** 10.1083/jcb.200403128. **PMID** 15504910. **PMC** PMC2172553. Full text.
- **Cells.** Human fibroblasts (WI38), myoblasts and myotubes, lymphoblastoid lines, FSHD myoblasts, a mouse-human hybrid with human chr4, a t(X;4) line.
- **What they measured.** The authors used 2D and 3D FISH to score telomeres and subtelomeres as nuclear periphery (within 0.6 µm of the edge), nucleolar periphery or interior.
- **Key numbers.** Of about 1000 telomeres, 83% were in the nucleoplasm, 17% at the nuclear periphery and 22% at the nucleolus.
- 4q35 was more peripheral than the 4p telomere or the chr4 centromere (78% vs 9% vs 28%).
- 17p and 17q were internal in 85% to 88% of nuclei.
- "10q localizes to the heterochromatic compartment in myoblasts (82%), either at the nuclear periphery (64%) or the nucleolus (18%)."
- D4Z4-containing loci were "four to five times more likely to occupy a peripheral heterochromatic location than are telomeres in general."
- The authors attributed 4q35 positioning to a sequence at the 4q tip "which is not D4Z4."
- **Supplement.** Figs. S1 to S3 (FSHD lines, nuclear volume), Videos 1 and 2.
- **Bearing on our claim.** Supports our C1 community, because 4q and 10q share D4Z4 and both sit at the heterochromatic periphery while most telomeres sit inside, which gives a shared address that can raise their contact frequency.

### Ottaviani2009
- **Citation.** Ottaviani A, Schluth-Bolard C, Rival-Gervier S, et al., Magdinier F. Identification of a perinuclear positioning element in human subtelomeres that requires A-type lamins and CTCF. EMBO J 2009, 28(16), 2428-2436.
- **DOI** 10.1038/emboj.2009.201. **PMID** 19644448. **PMC** PMC2735173. Abstract only (PMC returned no full text).
- **Cells.** Human cell lines (the abstract does not name them).
- **Key result.** An 80 bp D4Z4 sequence is enough to move an adjacent telomere to the nuclear periphery, and this needs CTCF and A-type lamins. The abstract gives no percentages.
- **Bearing on our claim.** Supports a sequence-encoded positioning element in a subtelomeric repeat, so a shared sequence can give two ends a shared nuclear address without any homology search.

### Masny2004
- **Citation.** Masny PS, Bengtsson U, Chung SA, Martin JH, van Engelen B, van der Maarel SM, Winokur ST. Localization of 4q35.2 to the nuclear periphery. Is FSHD a nuclear envelope disease? Hum Mol Genet 2004, 13(17), 1857-1871.
- **DOI** 10.1093/hmg/ddh205. **PMID** 15238509. Abstract only.
- **Cells.** Human myoblasts, myotubes, fibroblasts, lymphoblasts, lamin A/C null fibroblasts.
- **Key result.** "In contrast to most other telomeres, the FSHD region at 4q35.2 localizes to the nuclear periphery", the association needs lamin A/C, and sequences proximal to D4Z4 sit closer to the periphery than D4Z4. The abstract gives no percentages.
- **Bearing on our claim.** Supports the 4q35 result of Tam2004 in an independent group.

### Weierich2003
- **Citation.** Weierich C, Brero A, Stein S, von Hase J, Cremer C, Cremer T, Solovei I. Three-dimensional arrangements of centromeres and telomeres in nuclei of human and murine lymphocytes. Chromosome Res 2003, 11(5), 485-502.
- **DOI** 10.1023/a:1025016828544. **PMID** 12971724. Abstract only.
- **Cells.** Human and mouse G0 lymphocytes.
- **Key result.** By 3D FISH, most centromeres sat in clusters at the nuclear periphery in both species, while telomere clusters sat mostly at the periphery in mouse and mostly in the interior in human. The abstract gives no counts.
- **Bearing on our claim.** Supports the existence of telomere clusters in human somatic nuclei, and warns that mouse and human differ in where those clusters sit.

## 4. Hi-C and long-read 3C in repeats and segmental duplications

### Zheng2019
- **Citation.** Zheng Y, Ay F, Keles S. Generative modeling of multi-mapping reads with mHi-C advances analysis of Hi-C studies. eLife 2019, 8, e38070.
- **DOI** 10.7554/eLife.38070. **PMID** 30702424. **PMC** PMC6450682. Full text.
- **Cells.** Human IMR90, GM12878 and A549, mouse ESC and cortex, Plasmodium falciparum (8 datasets, read lengths 36 to 151 bp).
- **What they measured.** The authors built a model that assigns each multi-read to one bin pair with a probability, and tested allocation accuracy by trimming 151 bp A549 reads to 36 to 125 bp, where the true origin is known.
- **Reads in repeats.** The authors defined multi-reads from up to 99 alternative hits in the BWA XA tag, discarded reads with more hits, and kept allocations with probability above 0.5.
- **Key numbers.** Multi-reads made up "approximately 10% of all the mappable read ends."
- Multi-reads raised depth by 18% to 23% for short reads and 10% to 15% for longer reads.
- Allocation accuracy was 70% to 90% for mHi-C against 20% to 35% for random allocation.
- "Allocations involving segmental duplication regions exhibit a systematically lower performance compared to other repeat classes", with a worst accuracy of 63%.
- The authors reported false positive TADs in the unique-read setting caused by missing reads in low-mappability regions.
- The authors noted that the "mHi-C model does not take into account potential copy number variations."
- **Supplement.** Supplementary file 1 (terminology), source data with Tables 1 to 4, figure supplements on accuracy by repeat class and false positive TADs.
- **Bearing on our claim.** Methodological caveat, because segmental duplications are the hardest class to place (about 1 in 3 allocations wrong in the worst case), which is why we model expected misassignment and subtract it.

### Yaffe2011
- **Citation.** Yaffe E, Tanay A. Probabilistic modeling of Hi-C contact maps eliminates systematic biases to characterize global chromosomal architecture. Nat Genet 2011, 43(11), 1059-1065.
- **DOI** 10.1038/ng.947. **PMID** 22001755. Abstract only.
- **Cells.** Human lymphoblastoid cells.
- **Key result.** The authors reported systematic Hi-C biases from restriction-site distance, GC content of ligation junctions and "sequence uniqueness", and corrected them with a probabilistic background model. The abstract gives no numbers.
- **Bearing on our claim.** Methodological caveat, because sequence uniqueness biases contact counts, so PHRs need a mappability-aware null.

### Imakaev2012
- **Citation.** Imakaev M, Fudenberg G, McCord RP, Naumova N, Goloborodko A, Lajoie BR, Dekker J, Mirny LA. Iterative correction of Hi-C data reveals hallmarks of chromosome organization. Nat Methods 2012, 9(10), 999-1003.
- **DOI** 10.1038/nmeth.2148. **PMID** 22941365. **PMC** PMC3816492. Full text (author manuscript without Online Methods or Supplementary Text).
- **Cells.** Human lymphoblastoid Hi-C (HindIII, NcoI) and TCC, mouse pro-B Hi-C.
- **What they measured.** The authors balanced Hi-C maps at 200 kb and 1 Mb under the assumption that biases factor into one value per locus (ICE), then decomposed the maps into eigenvectors.
- **Key numbers.** A bias matrix with fragment length, GC content and mappability factored into two vectors, "explaining 99.99% of the variance."
- ICE and the earlier method agreed with r = 0.98.
- Inter-arm maps showed "an enrichment of centromere-centromere and telomere-telomere contacts."
- **Limit.** ICE corrects per-locus visibility at the bin size and does not address reads placed on the wrong paralog.
- **Supplement.** Supplementary Figs. 1 to 10, Table 1 and Text are cited but absent from the PMC copy.
- **Bearing on our claim.** Supports telomere-telomere contact enrichment between chromosome arms in human Hi-C, and is a caveat because balancing cannot remove pairwise misassignment between PHR copies.

### Deshpande2022
- **Citation.** Deshpande AS, Ulahannan N, Pendleton M, et al., Imielinski M. Identifying synergistic high-order 3D chromatin conformations from genome-scale nanopore concatemer sequencing. Nat Biotechnol 2022, 40(10), 1488-1499.
- **DOI** 10.1038/s41587-022-01289-z. **PMID** 35637420. Abstract only.
- **Cells.** Human cell lines, including prostate and breast cancer lines.
- **Key result.** The authors developed Pore-C, which reads 3C concatemers with nanopore sequencing, and Chromunity, a test for sets of loci in high-order contact. The abstract gives no mapping numbers.
- **Bearing on our claim.** Methodological source for our Pore-C data, and the abstract does not address mapping in repeats.

### McGinty2025
- **Citation.** McGinty SP, Kaya G, Sim SB, et al., Korlach J, Dennis MY. CiFi. Accurate long-read chromosome conformation capture with low-input requirements. Nat Commun 2025, 17(1), 215.
- **DOI** 10.1038/s41467-025-66918-y. **PMID** 41360792. **PMC** PMC12780124. Full text.
- **Cells.** Human GM12878 (DpnII and HindIII), a single Anopheles coluzzii mosquito, a single Ceratitis capitata fly, compared with Illumina Hi-C and Pore-C of GM12878 on T2T-CHM13v2.0.
- **What they measured.** The authors sequenced 3C concatemers with PacBio HiFi, split reads into segments, mapped them with minimap2, and compared mapping by repeat class, phasing and contact maps with Hi-C and Pore-C.
- **Key numbers.** Reads had a median length of 7.6 kb, with a median of 17 segments of 350 bp (DpnII) or 2 segments of 1893 bp (HindIII).
- In segmental duplications and centromeres, 33% to 37% of Illumina Hi-C reads reached MAPQ 1 or more, against 83% to 89% of CiFi HindIII segments.
- CiFi and Hi-C maps correlated with r² = 0.92 in unique regions and r² = 0.71 in segmental duplications and centromeres.
- TAD gaps fell in segmental duplications from 18% (Hi-C) to 8.6% (CiFi).
- **Reads in repeats.** All contact matrices used MAPQ 1 or more, and the authors did not model multi-reads.
- **Supplement.** Supplementary Data 1 to 3, Figs. 4 to 7 (mapping at each MAPQ cutoff, correlation by region), Tables 2 to 4, BioProject PRJEB83708.
- **Bearing on our claim.** Supports our use of CiFi as the unique-read check, because short reads lose about two thirds of reads in segmental duplications while CiFi keeps most of them.

## Papers per topic

| Topic | Papers | Full text | Abstract only |
|---|---|---|---|
| 1. Repeat clustering | 4 | Lu2021, Lu2020, Hall2024, Quinodoz2018 | none |
| 2. Homology and proximity | 6 | AlHajAbed2019, Erceg2019, Lee2016, Linardopoulou2005, Genutis2025 | Agmon2013 |
| 3. Subtelomere positioning | 6 | Scherthan1996, Zuo2021, Tam2004 | Ottaviani2009, Masny2004, Weierich2003 |
| 4. Hi-C artefacts | 5 | Zheng2019, Imakaev2012, McGinty2025 | Yaffe2011, Deshpande2022 |

## What the literature does and does not show

None of the 21 papers measured contacts between individual near-identical repeat copies on different chromosomes.
Lu2021 and Hall2024 worked with repeat density per bin (10 kb to 100 kb), and Quinodoz2018 removed repeat reads.
AlHajAbed2019 and Erceg2019 measured pairing only between allelic homologs and excluded repeats and duplications.
Zheng2019 and McGinty2025 show that segmental duplications are the region where short-read Hi-C is least reliable.
Lee2016 and Agmon2013 show the reverse direction, that proximity predicts ectopic recombination in yeast.

## How to use in the paper and rebuttal

1. In the Discussion, we can separate two scales.
Lu2021 and Hall2024 describe clustering of whole repeat families over 10 kb to 10 Mb blocks that tracks A/B compartments, and the authors of Lu2021 state that they "cannot firmly exclude" that the repeats only mark chromatin state.
Our signal is between specific PHR pairs ranked by sequence identity, so we should add a test that A/B compartment and Alu/L1 density per PHR do not explain the similarity-contact correlation (for example a partial Mantel test with a compartment-similarity matrix).

2. In the rebuttal on multi-mapping, we can cite Zheng2019 for the size of the problem (63% worst allocation accuracy in segmental duplications) and Erceg2019 for the logic of our correction.
Erceg and colleagues estimated read-assignment error from the data, subtracted it, and showed that a tiny error rate can match a true signal, which is the same reasoning as our null simulation and error subtraction.
We should say plainly that our own simulation finds Hi-C errors alone reach a Mantel rho as high as the real one, so the Hi-C result rests on the residual after subtraction and on the long reads.

3. For the long-read argument, we can cite McGinty2025.
In segmental duplications 33% to 37% of Illumina Hi-C reads pass MAPQ 1, against 83% to 89% of CiFi segments, which is why we treat Pore-C and CiFi unique reads as the main test and our matched non-subtelomeric segmental duplication control as the comparison.

4. For the biology, we can place our human and mouse results next to Zuo2021, Scherthan1996 and Imakaev2012.
Imakaev and colleagues reported telomere-telomere enrichment in human Hi-C between arms, Zuo and colleagues found contacts between ends of non-homologous mouse chromosomes over about 20% of their length at zygotene that need the LINC complex, and Scherthan and colleagues saw the bouquet in human spermatocytes.
We should note that Zuo and colleagues did not rank chromosome pairs by shared sequence, which is what our data add.

5. For the 4q/10q (C1) community, we can cite Tam2004, Masny2004 and Ottaviani2009.
Tam and colleagues placed 4q35 at the periphery in 78% of nuclei and 10q in the heterochromatic compartment in 82%, against 17% of all telomeres at the periphery, and Ottaviani and colleagues found an 80 bp D4Z4 element that moves a telomere to the periphery.
This gives a shared-address explanation for part of the C1 contact signal that does not need homology search, and we should present it as a second mechanism that also links sequence to proximity.

6. For the causal direction, we can cite Lee2016, Agmon2013 and Linardopoulou2005 to argue that proximity and exchange feed each other.
Lee and colleagues found that Hi-C contact predicts ectopic repair with r = 0.85, and Linardopoulou and colleagues proposed, without measuring it, that telomere clustering favours exchange between chromosome ends.
We should keep the sentence about direction as a hypothesis, because no paper here and none of our analyses tests it.
