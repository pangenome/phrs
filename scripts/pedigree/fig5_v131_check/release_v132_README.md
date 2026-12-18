# WashU pedigree assemblies v1.3.2

We corrected the released v1.3.1 assemblies of the four sequenced members of the WashU pedigree with each person's own reads.

| sample | relationship |
|---|---|
| PAN010 | grandmother (mother of PAN027) |
| PAN011 | grandfather (father of PAN027) |
| PAN027 | mother (daughter of PAN010 and PAN011, haplotype 1 maternal, haplotype 2 paternal) |
| PAN028 | granddaughter (daughter of PAN027, father not sequenced) |

Haplotype 1 and 2 keep the names and contig order of the release (`SAMPLE#1`, `SAMPLE#2`).
VCF positions are 1-based on the released v1.3.1 assemblies.

## What we changed

We aligned all reads of each person (Illumina and Element short reads from the cell line, Illumina short reads from blood, PacBio HiFi long reads from blood and ONT duplex long reads from the cell line) to that person's v1.3.1 assembly.
Where the long reads showed a local assembly problem (HiFi depth at most a quarter of the contig median, or clustered HiFi differences), we reassembled the region from the person's HiFi and ONT reads (hifiasm 0.25.0, Flye) and kept the new sequence only when more HiFi and more ONT reads aligned better to it and the Illumina error k-mers (Merqury) did not rise.
We also fixed two chromosome ends (Details).
Elsewhere we called variants with Parabricks 4.7.1 DeepVariant and changed the assembly where both cell-line short-read sets called the same homozygous allele and the blood Illumina reads confirmed it, or where HiFi and ONT both called it.
At repeats where the Element reads showed two lengths and the assembly carried neither, we gave each haplotype the length that its other haplotype lacked.
In the two children we took repeat lengths at heterozygous sites from the copy inherited from a parent.
We repeated the calls on the corrected sequence until no correctable site was left.
We used data of relatives to decide 7,328 changes, all 1-2 bp repeat lengths, and to leave 133 further sites unchanged.

| kind of change | `SRC` in the VCF | PAN010 | PAN011 | PAN027 | PAN028 | all |
|---|---|---|---|---|---|---|
| changes in regions reassembled from long reads | `local_reassembly`, `reassembly` | 91 | 89 | 45 | 90 | 315 |
| short-read calls confirmed by the blood reads | `rule_repeat`, `rule_long`, `r2_*`, `r3_*` | 1,033 | 3,007 | 316 | 2,225 | 6,581 |
| repeat lengths at sites with two alleles | `multi` | 9,377 | 21,940 | 2,197 | 14,574 | 48,088 |
| children's repeat lengths from the inherited parental copy | `het_phased` | 0 | 0 | 532 | 6,472 | 7,004 |
| repeat lengths confirmed in relatives | `r4_rel` | 43 | 205 | 10 | 66 | 324 |
| calls of both HiFi and ONT | `long_both` | 156 | 150 | 342 | 433 | 1,081 |
| one homopolymer length checked read by read | `site_check` | 0 | 0 | 0 | 1 | 1 |
| all | | 10,700 | 25,391 | 3,442 | 23,861 | 63,394 |

Merqury QV (k = 21, the person's own Illumina reads) rose in all 8 haplotypes over v1.3.1.

| sample | hap | QV v1.3.1 | QV v1.3.2 | error k-mers v1.3.1 | v1.3.2 |
|---|---|---|---|---|---|
| PAN010 | 1 | 56.8222 | 57.2218 | 131,818 | 120,229 |
| PAN010 | 2 | 57.5283 | 57.6214 | 112,530 | 110,142 |
| PAN011 | 1 | 59.4083 | 59.8057 | 72,810 | 66,443 |
| PAN011 | 2 | 57.6663 | 58.2522 | 104,882 | 91,645 |
| PAN027 | 1 | 59.6687 | 60.1601 | 68,406 | 61,088 |
| PAN027 | 2 | 60.8181 | 60.9347 | 52,626 | 51,232 |
| PAN028 | 1 | 58.5194 | 60.1320 | 89,281 | 61,589 |
| PAN028 | 2 | 57.2298 | 59.0986 | 120,177 | 78,151 |

The QV above uses the Illumina reads of the cell line. `tables/qv_by_read_source.tsv` gives the QV from each other short-read set of the same person: Element reads of the cell line, Illumina reads of blood, and all short reads together. With every one of the four read sets, v1.3.2 has fewer error k-mers than v1.3.1 in all 8 haplotypes. The four QVs measure different things and are not comparable with each other. The blood reads have a median depth of 7-10, so many correct k-mers are missing from them and their QV is 33.7-45.2. Element reads give a lower QV than Illumina (51.7-53.8 against 56.8-60.9) because their depth falls with GC content: in PAN010 h1 (1 kb windows of v1.3.1), Element depth is 0.55 of its median at GC >= 70% while Illumina stays between 0.95 and 1.06 at every GC level, and 66% of the error k-mers found only with Element lie in windows where Element depth is low and Illumina depth is not. All short reads together give the highest QV (59.4-68.5) because a k-mer missing from one read set is often present in another, but read errors in the larger set can also match assembly errors and hide them, so we do not use it as the main value.

The number of N bases is unchanged in all 8 haplotypes (`tables/assembly_summary.tsv`).

## Details

**Local reassemblies from long reads (`local_reassembly`).** We flagged 10 kb bins where the person's HiFi depth fell to at most a quarter of the contig median, or where the HiFi reads carried at least three single-nucleotide differences at depth at least 3 (1,571 regions in the four people). We reassembled each region +-400 kb with hifiasm 0.25.0 from the person's HiFi reads, ONT reads or both, and applied a replacement only when more of the person's HiFi reads and more of their ONT reads aligned better to it, and only when it did not raise the Merqury error k-mers (Illumina) within 1 kb. We polished the replaced pieces with the person's HiFi reads. We fixed two chromosome ends: the last 63,011 bp of PAN011 haplotype 2 chr9q, replaced with 60,307 bp assembled from his HiFi reads, and a 10,434 bp tail without telomeric repeats beyond the telomere of PAN027 haplotype 1 chr22q, removed. We put the released sequence back at 110 differences that only the released assemblies of the relatives carried and that raised the person's Merqury error k-mers. These make 311 changes.

We aligned each read set of a person to each of the person's haplotypes and called variants with Parabricks 4.7.1 DeepVariant.
A candidate is a position where the assembly carries a base that the person's reads do not carry.

**Short-read rule (`rule_repeat`, `rule_long`, Q100 style).**
- Candidates: Illumina and Element (cell line) both call the same homozygous alternative allele, PASS, GQ >= 20 in both, depth >= 20 and < 2x the median in both, outside the IG, TR and HLA loci.
- `rule_repeat`: a 1-2 bp insertion or deletion in a homopolymer (>= 4 bases) or a dinucleotide repeat (>= 3 units), confirmed homozygous by the blood Illumina reads.
- `rule_long`: confirmed homozygous by the blood Illumina reads and by the long reads (HiFi from blood, or ONT duplex where HiFi has fewer than 5 reads).
- We kept the assembly where the long reads carry the assembly base in >= 90% of reads, and where the blood Illumina reads carry the assembly base (a cell-line change).

**Sites with two alleles (`multi`).** Where Element calls two different insertion or deletion alleles at one repeat (GT 1/2) and the assembly carries neither, we gave the haplotype the allele that the sister haplotype does not carry. We required Element read lengths at the repeat to support both alleles (>= 10 reads, >= 25% at each allele, <= 10% at the assembly length) and the blood reads not to contradict.

**Heterozygous sites in the children phased by the parents (`het_phased`, PAN027 and PAN028).** For 1-2 bp insertions or deletions in repeats called heterozygous in the child, we found the run in the parent haplotype that the child inherited (identical 2 kb flanks) and took its length after the parent's own corrections. We applied the change only when the parent's Element reads confirmed that length (>= 10 reads, >= 25% at the inherited length and >= 80% at the lengths of the two parental haplotypes).

**Changes seen by both long-read technologies (`long_both`).** HiFi and ONT duplex both call the same homozygous alternative allele (PASS, GQ >= 20), with no other change within 10 bp, outside the IG, TR and HLA loci, and the change does not raise the Merqury error k-mers.

**Guards.**
- Paralog guard: in sequence where fewer than 90% of the Element bases within 50 bp have MAPQ >= 20, we applied a short-read change only when HiFi or ONT DeepVariant supports it and neither calls the opposite.
- We dropped any other change within 50 bp of a `local_reassembly` change.
- Two changes whose REF spans overlap were both dropped.

**Four local reassemblies (`reassembly`).** We reassembled regions dense in Merqury error k-mers from the person's HiFi and ONT reads (hifiasm 0.25.0 `--ul`, Flye) and replaced a region only when the person's HiFi and ONT reads aligned better to the new sequence and the Illumina error k-mers fell.

| haplotype | v1.3.1 interval | replaced by | evidence |
|---|---|---|---|
| PAN028#2 chrX | 840,046-1,034,779 (194,734 bp) | 195,126 bp | reads aligning better/worse: HiFi 101/11, ONT duplex 87/37, Illumina error k-mers 10,649 -> 339 |
| PAN028#2 chr19 | 38,145,141-38,380,004 (234,864 bp) | 235,306 bp | HiFi 67/1, ONT duplex 166/43, Illumina error k-mers 25,343 -> 18 |
| PAN011#2 chr4 | 189,453,333-189,509,868 (56,536 bp) | 57,039 bp | HiFi differences per kb 1.899 -> 1.677, ONT duplex 3.984 -> 2.106, Illumina error k-mers 1,285 -> 103, PAN027 paternal copy NM 220 -> 89 |
| PAN010#2 chr19 | 61,243,652-61,263,407 (19,756 bp) | 19,828 bp | HiFi differences per kb 2.021 -> 1.452, ONT duplex 3.732 -> 1.713, Illumina error k-mers 232 -> 51, PAN027 haplotype 1 and PAN028 haplotype 1 carry the new sequence over 29,042 and 28,776 of 29,828 bp |

**Repeats confirmed by the relatives (`r4_rel`).** Where Illumina and Element both call a 1-2 bp insertion or deletion in a repeat homozygous but the blood Illumina reads (median depth 7-10) do not confirm it, we found the same inherited copy in the relatives along the lines of descent (identical 2 kb flanks on both sides). We applied the change when, in at least one relative, the relative's own long-read assembly already carries the new length and the relative's Element reads confirm it (>= 10 reads, >= 25% at the new length, >= 80% at the lengths of the relative's two haplotypes), and no relative carries the assembly length. We kept the assembly where a relative carries the assembly length and not the new one (23 sites, changes of the cell line). Of the 798 such sites, 324 were changed, 23 kept, and 451 stay as they are: 333 with no relative carrying the same copy, 101 without clear relative evidence, 2 where relatives disagree, 14 where the relatives' support rests only on their own short-read corrections, and 1 within 150 bp of an earlier change.

**Iteration until no correctable candidate is left (`r2_*`, `r3_*`).**
- Round 2: we re-aligned the three short-read sets to the corrected assemblies, called again and applied the same rule (23 changes).
- Round 3: candidates of round 2 that sit next to an earlier change, inside bases inserted by an earlier change or inside a reassembled region, checked with the long reads re-aligned around them (112 changes).
- Convergence: around every change of rounds 2, 3 and 4 we re-aligned the short reads to the corrected sequence (+-3 kb) and called again. No new candidate is left (7 candidates, all already decided by the rule, 6 of them without long-read coverage).

A `local_reassembly` change in `changes/changes.tsv` groups its records. 155 more changes of the short-read build lie inside reassembled regions (152 in the two PAN028#2 regions, 3 in PAN010#2 chr19) and are replaced by them.

**One homopolymer checked read by read (`site_check`).** PAN028 haplotype 2 chr18 at 64,200,262 (v1.3.2) carried 5 T in copy 14 of an 18-copy 44 bp tandem unit. 9 of 9 ONT duplex reads, 45 of 45 short reads and the same copy in PAN027 (mother) and PAN011 (grandfather) carry 4 T, so we set 4 T. The Merqury error k-mers of every short-read set are unchanged by this change.

## Files

- `assemblies/SAMPLE#HAP.fa.gz` (bgzip, with .fai and .gzi): the corrected assemblies. md5 in `manifest.tsv`.
- `manifest.tsv`: version, sample, haplotype, path, bytes, contigs, bp, md5 of the bgzipped file.
- `original_contig_lengths.tsv`: contig lengths of the released v1.3.1 assemblies.
- `vcf/SAMPLE.hapH.v1.3.1_to_v1.3.2.vcf.gz` (with .csi): every difference between v1.3.1 and v1.3.2 on the released coordinates, one haploid VCF per haplotype (71,393 records in all). REF is the released sequence, ALT the v1.3.2 sequence, INFO `SRC` the kind of change (table above). Each of the four `reassembly` regions is one record. A `local_reassembly` change is written as its separate differences (311 changes, 8,329 records), which is why the VCFs hold more records (71,393) than `changes/changes.tsv` lists applied changes (63,394). Where a later change touches an earlier one, the two are one record with `SRC` joined by `+`. We checked that `bcftools consensus` of the released haplotype with this VCF gives the v1.3.2 FASTA, identical in all 23 contigs of all 8 haplotypes.
- `chain/SAMPLE.hapH.v1.3.1_to_v1.3.2.chain`: UCSC chain from the released to the v1.3.2 coordinates (written by the same `bcftools consensus`), to lift annotations with liftOver or CrossMap.
- `changes/changes.tsv`: one row per change (v1.3.1 and v1.3.2 coordinates, bp removed and inserted, source, class `small` or `structural` (> 50 bp), status). `changes.summary.tsv` counts them, `changes.structural.tsv` lists the 283 structural ones.
- `tables/qv.tsv`: Merqury error k-mers and QV per haplotype for v1.3.1 and v1.3.2.
- `tables/qv_by_read_source.tsv`: error k-mers and QV per haplotype and version from each short-read set (Illumina cell line, Element cell line, Illumina blood, all short reads together).
- `tables/assembly_summary.tsv`: contigs, bp and N bases per haplotype for v1.3.1 and v1.3.2.
- `figures/2_quality.png`: QV per haplotype for v1.3.1 and v1.3.2. `figures/where_we_corrected_v1.3.2.png`: where the changes are on the v1.3.1 coordinates. Both drawn by `plot_v132.py` from `tables/qv.tsv`, `changes/changes.tsv` and `original_contig_lengths.tsv`.
- `for_collaborators/`: the VCF and chain files on the contig names of the downloaded v1.3.1 files (`SAMPLE_hapH.polished.v1.3.1.fasta`), the md5 of those files (`input_md5.tsv`) and the M5 of every contig of the consensus (`v132_M5.tsv`), checked equal to the assemblies of this folder.

## Reproducibility

The scripts are in `scripts/pedigree/fig5_v131_check/` of https://github.com/pangenome/phrs.
`run_v132.sh` runs the whole correction from the alignments and DeepVariant calls (rule, multi, het, full build, reassembly pieces, rounds 2, 3 and 4, convergence). We re-ran it from the existing alignments and compared every output with this release: the steps up to round 3 gave 119 of 119 files identical, assemblies included, and a rerun of round 4 and of the convergence check gave identical relatives' tables, round-4 assemblies, VCFs and candidate list. After the fourth reassembly (PAN010#2 chr19) we re-ran it from the reassembly step on all 8 haplotypes: the 7 haplotypes without a new piece came out byte-identical to the earlier release, with identical VCF and chain files.
`release_v132_vcf.py` writes the VCF and chain files, `v132_ledger.py` the change list and `make_v132_package.sh` this folder.
`fix_site.py` and `fix_chr18.sbatch` make the `site_check` change, and `update_v132_site.sbatch` puts it in this folder.
