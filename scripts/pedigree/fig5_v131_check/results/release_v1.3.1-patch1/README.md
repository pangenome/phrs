# WashU pedigree assemblies v1.3.1-patch1

We corrected the released v1.3.1 assemblies of the four sequenced members of the WashU pedigree.

| sample | relationship |
|---|---|
| PAN010 | grandmother (mother of PAN027) |
| PAN011 | grandfather (father of PAN027) |
| PAN027 | mother (daughter of PAN010 and PAN011, haplotype 1 maternal, haplotype 2 paternal) |
| PAN028 | granddaughter (daughter of PAN027, father not sequenced) |

Haplotype 1 and 2 keep the names and contig order of the release (`SAMPLE#1`, `SAMPLE#2`).
Every coordinate in this folder is 0-based, end excluded, on the released v1.3.1 assemblies unless a column says `final`.

## What we changed

**1. Local reassembly of flagged regions (G1).**
- We flagged 10 kb bins where the person's HiFi depth fell to at most a quarter of the contig median, or where the HiFi reads carried at least three single-nucleotide differences at depth at least 3 (1,571 regions in the four people).
- For each region we reassembled the region +- 400 kb with hifiasm 0.25.0 from the person's HiFi reads, ONT reads or both, and took as replacement a contig that matched the assembly exactly over at least 5 kb on each side.
- We applied a replacement only when more of the person's HiFi reads and more of their ONT reads aligned better to it than to the assembled sequence.
- We changed only the error. We aligned each replacement end to end to the released sequence (WFA2-lib, gap-affine 2-piece) and applied only the differences inside the flagged window. Differences closer than 5 kb count as one group.
- We polished the replaced pieces with the person's HiFi reads.
- We dropped every replacement that raised the number of assembly 21-mers absent from the person's Illumina reads (Merqury error k-mers) within 1 kb, before and again after polishing, and rebuilt the assembly from the release without them.
- We did not apply any replacement whose window held at least 100 kb of N.

**2. Two chromosome-end fixes.**
- **PAN011 haplotype 2, chr9q.** We replaced the last 63,011 bp with 60,307 bp of a contig that hifiasm assembled from PAN011's HiFi reads alone, then polished the inserted piece with his HiFi reads. On the release 19 of the 23 HiFi reads aligned past the junction have MAPQ 0, on patch1 0 of 61, and 7 HiFi reads instead of 1 align with at least 1 kb on both sides of the junction. In 10 kb windows the released end matched the paternal chr9 of PAN027 down to 98.2% identity, and the corrected end matches it at 99.7% or more.
- **PAN027 haplotype 1, chr22q.** We removed a 10,434 bp tail without telomeric repeats that lay beyond the q-arm telomere. It held 5,661 Merqury error k-mers. No HiFi read aligns past the cut, and the 1,599 ONT reads that align to the tail match it at 75.5% median identity (`figures/4_end_fixes.png`).

**3. Check against the relatives, one difference at a time.**
- For every difference between the released and the corrected sequence we took both versions with 100 bp on each side and searched them, base for base, in the released assemblies of the relatives (PAN010 and PAN011 against PAN027 and PAN028, PAN027 against PAN010, PAN011 and PAN028, PAN028 against PAN027).
- When the relatives carried only the released version on the same chromosome and the person's Merqury error k-mers rose at that difference, we put the released base back.
- We put back 110 differences (PAN010 11, PAN011 50, PAN027 7, PAN028 42). 95 of them are 1 bp insertions or deletions, 92 of these inside a run of the same base. One is the 4-A run at PAN011 haplotype 2 chr9q 133,686,745, where 57 of the 59 HiFi reads with this context and all 39 copies of the same context at the chromosome ends of the four people carry 4 A.

## Numbers

| sample | G1 pieces | end fixes | changes | within 500 kb of a chromosome end | differences put back after the family check |
|---|---|---|---|---|---|
| PAN010 | 90 | 0 | 90 | 16 | 11 |
| PAN011 | 87 | 1 | 88 | 7 | 50 |
| PAN027 | 44 | 1 | 45 | 11 | 7 |
| PAN028 | 88 | 0 | 88 | 17 | 42 |
| all | 309 | 2 | 311 | 51 | 110 |

No change raises the Merqury error k-mers within 1 kb in the corrected assemblies.
Merqury QV (k = 21, the person's own Illumina reads) rose in all 8 haplotypes.

| sample | hap | QV v1.3.1 | QV v1.3.1-patch1 | error k-mers v1.3.1 | error k-mers v1.3.1-patch1 |
|---|---|---|---|---|---|
| PAN010 | 1 | 56.8222 | 57.1689 | 131,818 | 121,702 |
| PAN010 | 2 | 57.5283 | 57.5644 | 112,530 | 111,598 |
| PAN011 | 1 | 59.4083 | 59.6962 | 72,810 | 68,140 |
| PAN011 | 2 | 57.6663 | 58.1285 | 104,882 | 94,293 |
| PAN027 | 1 | 59.6687 | 60.1302 | 68,406 | 61,510 |
| PAN027 | 2 | 60.8181 | 60.8944 | 52,626 | 51,710 |
| PAN028 | 1 | 58.5194 | 59.9596 | 89,281 | 64,082 |
| PAN028 | 2 | 57.2298 | 57.3822 | 120,177 | 116,033 |

The number of N bases and N runs is unchanged in all 8 haplotypes.

Kind of error (311 changes): 222 indels shorter than 50 bp only, 63 with an insertion or deletion of at least 50 bp, 24 substitutions only, 2 chromosome-end fixes.

## Files

- `assemblies/SAMPLE#HAP.fa.gz` (bgzip, with .fai and .gzi): the corrected assemblies. md5 in `manifest.tsv`.
- `manifest.tsv`: version, sample, haplotype, path, bytes, contigs, bp, md5 of the bgzipped file.
- `original_contig_lengths.tsv`: contig lengths of the released v1.3.1 assemblies.
- `corrections/corrections.bed`: genome-wide, one BED9 line per change on the released assemblies (contig names `SAMPLE#HAP#chrN`).
  - Name field: `change_id|class|sub=..,indel<50=..,indel>=50=..|SAMPLE`.
  - itemRgb by class: red = insertion or deletion >= 50 bp, blue = indels < 50 bp, purple = substitutions only, orange = chromosome-end fix.
  - A pure insertion is written as the 1 bp before the insertion point.
- `corrections/corrections.tsv`: one row per change, with the corrected coordinates and the kind of error.
  - We aligned the corrected sequence (+-2 kb) to the released one (+-2 kb) with minimap2 `-cx asm20 --eqx`.
  - `read_signal` gives the reason we flagged the region: `low_depth`, `snv` or `both`.
- `corrections/corrections.subtelomeres.bed` and `.tsv`: the same, only the 51 changes within 500 kb of a contig end.
- `tables/v131p1.SAMPLE.changes.tsv`: one row per change (`step` G1, `end_replace` or `tip_trim`, released and corrected interval, hifiasm input, HiFi and ONT votes, Merqury error k-mers within 1 kb before and after, reason).
- `tables/v131p1.SAMPLE.summary.tsv`: one row per haplotype (contigs, bp, N, N runs, Merqury error k-mers and QV before and after, change counts).
- `tables/v131p1.SAMPLE.family_sites.tsv`: the relatives check after the corrections, one row per difference (released and corrected interval, Merqury error k-mers, `call` over all copies, `call_same_chr` over the copies on the same chromosome, and per relative the copies that carry each version). `call`: `corrected` (relatives carry only the corrected version), `released` (only the released one), `both`, `neither` (no exact copy in the relatives).
- `tables/v131p1.SAMPLE.family_summary.tsv`: the same calls counted per change.
- `tables/v131p1.SAMPLE.reverts.tsv`: the differences we put back to the released version, with their sequence context.
- `vcf/SAMPLE.hapH.vcf.gz` (with .csi): every base difference between v1.3.1 and v1.3.1-patch1 on the released coordinates, one haploid VCF per haplotype (8,329 records in all). REF is the released sequence, ALT the patch1 sequence. INFO gives the change (`CHANGE`, `STEP`) and the relatives check of the differences in the record (`FAMILY`). We checked that `bcftools consensus` of the released haplotype with this VCF gives the patch1 FASTA, identical in all 23 contigs of all 8 haplotypes.
- `chain/SAMPLE.hapH.v1.3.1_to_patch1.chain`: UCSC chain from the released to the patch1 coordinates (written by the same `bcftools consensus`), to lift annotations with liftOver or CrossMap.
- `zoom_data/`: the data behind `figures/3_largest_corrections.png`.
- `endfix_reads/`: the data behind `figures/4_end_fixes.png`. `windows.tsv` gives the two windows (junction - 40 kb to the contig end, released and patch1 coordinates). `reads.tsv` has one row per alignment record of the person's HiFi and ONT reads in those windows, mapped once to the released and once to the patch1 diploid with the whole-genome parameters (label `FIX_TECH_rel` or `_fin`, flag, position, MAPQ, read length, clipped bases, NM).
- `figures/`: 16:9 images.
  - `1_method.png`: the steps.
  - `2_quality.png`: QV and error k-mers per haplotype.
  - `genome_wide_v1.3.1-patch1.png`: where the 311 changes are, by kind.
  - `3_largest_corrections.png`: the 6 G1 changes with the most differing bases, released and patch1 sequence side by side.
  - `4_end_fixes.png`: the two chromosome-end fixes, released and patch1 sequence with the person's reads aligned to each.

## Reproducibility

The scripts are in `scripts/pedigree/fig5_v131_check/` of https://github.com/pangenome/phrs.
- `g1_rebuild.sh` (one job per person, `g1_rebuild_person.sbatch`, `--trim yes --fixes g1_manual_fixes_minimal.tsv`) rebuilds each assembly from the release.
- `g1_final_check.sbatch` runs Merqury per change after polishing, and `g1_round3.sbatch` rebuilds without the changes that raise error k-mers.
- `family_check.sbatch` (`family_sites.py`) runs the relatives check, and `revert.sbatch` puts back the differences.
- `make_patch1_package.sbatch` builds this folder, `patch1_vcf.sbatch` the VCF and chain files, `zoom_figdata.sbatch` the zoom data, `endfix_reads_patch1.sbatch` the end-fix reads, and `plot_patch1.py`, `plot_release.py`, `plot_zoom.py`, `plot_endfix.py` the figures.

## Notes for the release

- **Two more differences put back in PAN011 haplotype 1, chr16 (final reverts rv2 and rv3).** The two 1 bp substitutions of change `142.g142` at 0-based 92,991,331 and 92,991,321 of `PAN011#1#chr16` (VCF POS 92,991,332 and 92,991,322, `FAMILY=released`: the relatives carry the released base) are not in `vcf/PAN011.hap1.vcf.gz` and its collaborator copy any more. We removed the two records, rebuilt the consensus and checked it. The consensus of the old VCF has the M5 of all 23 contigs of the package of 2026-12-04, and the consensus of the new VCF differs from it in no contig but chr16, and there in exactly 2 bases (the released base instead of the corrected one). Chain files are unchanged (the substitutions do not move coordinates). The QV and error k-mers of PAN011 haplotype 1 in the table above are those measured on this assembly on 2026-12-05 (68,140 and 59.6962). The per-change tables (`tables/v131p1.PAN011.*`, `corrections/`) and the figures still list the state before these two reverts (PAN011 haplotype 1, change `142.g142`: 2 substitutions more, 2 rows missing in `reverts.tsv`).
- **PAN010 haplotype 2, chrXp, 0-4 kb.** The (CCCCAA)n tract is absent from her Illumina reads. We left it as is.
- **D4Z4 on chr10q.** The PAN011 haplotype-2 array has two lengths in his ONT reads: 8 of 16 spanning reads match the assembly (about 8 units) and 8 carry a 32.6-39.5 kb longer array. PAN027's paternal copy has the long array in all 45 spanning reads. We did not change these arrays.
