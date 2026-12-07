How we curated, one person at a time and using only that person's own reads:
1. We flagged 10 kb windows where the HiFi depth fell to a quarter of the contig median or less, or where the HiFi reads carried at least three single-base differences (1,571 regions).
2. For each region we reassembled it (+-400 kb) with hifiasm 0.25.0 from the person's HiFi and ONT reads, and took a contig that matched the released assembly exactly over at least 5 kb on both sides.
3. We applied a replacement only when more of the person's HiFi reads and more of their ONT reads aligned better to it than to the released sequence. We aligned the replacement base by base to the released sequence and applied only the differences, then polished them with the person's HiFi reads.
4. We dropped every change that raised the Merqury error k-mers (assembly 21-mers absent from the person's Illumina reads) within 1 kb.
5. We compared every difference with the released assemblies of the relatives. Where the relatives carried only the released version and the error k-mers rose, we put the released base back (110 differences).
6. Two chromosome-end fixes: PAN011 haplotype 2 chr9q (last 63 kb replaced by a HiFi-only contig) and PAN027 haplotype 1 chr22q (10 kb tail beyond the telomere removed).

Result: 311 changes (PAN010 90, PAN011 88, PAN027 45, PAN028 88) and 8,329 VCF records (2,223 single-base substitutions, 591 longer substitutions, 3,894 records with a longer ALT, 1,621 with a shorter ALT). Merqury QV rose in all 8 haplotypes, from 56.82-60.82 to 57.17-60.89 (smallest gain 0.04, PAN010 haplotype 2, largest 1.44, PAN028 haplotype 1). The number of N bases is unchanged. We did not touch the D4Z4 arrays on chr10q nor the (CCCCAA)n tract of PAN010 haplotype 2 chrXp.

A second round using all the reads of every person, short reads included, is in progress and will be released as v1.3.2.
