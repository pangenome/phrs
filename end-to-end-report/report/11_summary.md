## Summary of key biological findings

1. **Subtelomeric regions form discrete communities of inter-chromosomal similarity.**
   - *What*: 41 chromosome arms cluster into 15 communities (arm level) and 50 (sequence level).
   - *Key metrics*: 232 individuals, 465 near-complete assemblies, 15,668 PHR sequences.
   - *Conclusion*: The community structure reflects shared duplicon content acquired through inter-chromosomal exchange and is consistent across all samples.

2. **Three categories of subtelomeric architecture.**
   - *What*: (a) Homogeneous arms with unique content (8/41 with 0% cross-arm). (b) Polymorphic arms with multiple subtelomeric types (34/41 spanning 2+ seq-level communities). (c) Fully interchangeable inter-chromosomal sharing (7/41 with 100% cross-arm).
   - *Conclusion*: This classification is novel and extends the qualitative patchwork model of Mefford & Trask (2002) with a quantitative framework.

3. **Recurrent inter-chromosomal exchange.**
   - *What*: At the arm level, 15.9% of sequences (2,484/15,668) show cross-arm affinity. At the sequence level (50 communities), 11.1% (1,740/15,668) remain cross-arm. Discordance rates up to 47.5%.
   - *Key metrics*: Linardopoulou et al. (2005) established that "human subtelomeres are hot spots of interchromosomal recombination and segmental duplication."
   - *Conclusion*: The data quantifies this at population scale. Discordance demonstrates this is a segregating polymorphism, though individual exchange events cannot be dated.

4. **Extensive gene repertoire overlap at acrocentric and sex chromosome subtelomeres.**
   - *What*: Acrocentric p-arms: chr13_p achieves complete gene overlap (score 1.000) toward all other acrocentric p-arms. PAR1/PAR2: complete gene overlap (score 1.000).
   - *Key metrics*: chr14_p (N=229) shows 83.0% cross-arm affinity with other acrocentric p-arms.
   - *Conclusion*: Consistent with recurrent inter-chromosomal exchange at rDNA-adjacent regions and obligate meiotic recombination at PAR.

5. **Population-specific exchange histories.**
   - *What*: 10 arm/community pairs show significant superpopulation bias (Fisher's exact, BH-corrected; 10 unique arms).
   - *Key metrics*: chr16_q cross-arm 70% AFR (60/86); chrX_p self-arm 82% AFR (18/22).
   - *Conclusion*: Consistent with population-specific exchange, but small sample sizes (chrY_p N=10, chr16_q N=86) and alternative explanations (drift, ILS) cannot be excluded without outgroup data.

6. **Subtelomeric gene content dominated by pseudogenes.**
   - *What*: Protein-coding 4–9% in most communities; PAR1 exception at 32.1%.
   - *Key metrics*: RPL23AP45 spans 10 communities/21 arms; SEPTIN14P22 spans 9 communities/22 arms. DUX4L specific to C1, MTCO to C7, SHOX to C15.
   - *Conclusion*: Consistent with telomere position effect (Mefford & Trask 2002, citing Baur et al. 2001).

7. **TAR1 as subtelomeric marker.**
   - *What*: Present in 94.6% of sequences and all 41 arms; virtually absent from PAR1.
   - *Key metrics*: TAR1 prevalence consistent across 1Mb analysis.
   - *Conclusion*: Consistent with different recombination mechanisms at PAR vs non-PAR subtelomeres. Whether TAR1 facilitates exchange or is co-transferred remains unclear.

8. **3D genome organization mirrors sequence communities.**
   - *What*: Four technologies, three cell types, and two organisms confirm community-structured 3D co-localization.
   - *Key metrics*: Human Hi-C B/W 0.027–0.074 (8 datasets); RPE-1 HPRC B/W 0.005–0.052 (3 datasets, PHR coords); Dip-C T2T 6.9% closer (16 cells, Fisher p=2.4e-05, Mantel rho=0.30); Sperm W/B=0.401 (60% closer, 20 cells); Mouse Hi-C per-arm-pair rho=0.57–0.72, Mantel rho=0.58–0.72 (4 meiotic stages, 1Mb windows, per-haplotype, PHR coords); 2Mb: Mantel rho=0.61–0.70; 4Mb: Mantel rho=0.65–0.73. Negative control: 7 non-sharing arms 11% farther in GM12878, 40% farther in sperm. Community-free arm-level: Dip-C rho=0.34, human Hi-C rho=0.66–0.83.
   - *Conclusion*: Sequence similarity correlates with 3D proximity across all tested samples, cell types, and organisms. Comprehensive exclusion controls confirm this is NOT driven by acrocentric chromosomes, sex chromosomes, or the strongest communities — Mantel rho increases from 0.66 to 0.79 (HG002) when excluding all acrocentric + sex arms, and from 0.15 to 0.72 (HG02148). The signal is driven by ordinary autosomal communities.

9. **Flanking unique-sequence regions show equal or stronger 3D signal.**
   - *What*: 100 kb flanking regions show stronger clustering than duplicated PHR (HG002: flanking (B/W=0.002) vs PHR (B/W=0.027) enrichment for HG002).
   - *Conclusion*: Rules out multi-mapping artifact. 3D clustering involves broader chromosomal domains. Multi-mapping suppresses PHR signal; flanking shows the true signal magnitude.

10. **C4 (chr7_q/chr12_q) as minimal-PHR positive control.**
    - *What*: Significant in 4/5 diploid Hi-C samples despite only 5–25 kb PHR and zero gene annotations.
    - *Conclusion*: Even minimal shared subtelomeric sequence coincides with 3D co-localization. The 3D signal is not driven by gene content.

11. **Community-specific 3D predictions confirmed.**
    - *What*: C7 co-localizes with nucleolar association. C1 peripheral, consistent with D4Z4-proximal lamin tethering (Masny et al. 2004). C14/C15 strongest in male samples.
    - *Key metrics*: Singleton communities (C8, C10, C13) show enrichment in highest-depth samples — this reflects homolog-homolog contacts, not inter-chromosomal co-localization.

12. **Two-domain subtelomeric model supported genome-wide.**
    - *What*: Flint/Mefford gradient confirmed on 39/48 arms, breakpoint structure on 39/41 testable arms, in 99.7% of individual haplotype sequences.
    - *Key metrics*: TTAGGG co-localization within 25 kb on 11/19 arms. Breakpoints 10–445 kb.
    - *Conclusion*: Extends the model from the handful of arms originally characterized by FISH to the entire human chromosome complement.

13. **chr16p subtelomeric allele-size polymorphism confirmed with a direct sequence measure.**
    - *What*: Tests the claim of Wilkie et al. (1991), repeated by Flint et al. (1997) and Mefford & Trask (2002), that 16p alleles differ by up to about 260 kb, with the long form at about 30% of alleles.
    - *Key metrics*: distance from the 16p telomere to POLR3K in 436 haplotypes: short alleles median 37.2 kb (n = 317), long alleles median 220.0 kb (n = 119, 173-420 kb); long fraction 27.3%; class medians differ by 183 kb and the extremes by 401 kb; 203 individuals at Hardy-Weinberg (exact p = 0.11); the PHR length of the same haplotype gives the same class in 436 of 436.
    - *Conclusion*: Two allele classes at the published frequency and Hardy-Weinberg proportions; the size difference brackets the 260 kb estimate; the extra sequence of the long allele is sequence shared with other chromosome ends.

---

