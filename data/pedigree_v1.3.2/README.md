# WashU pedigree assemblies v1.3.2

v1.3.2 corrects base errors, small insertions and deletions, four misassembled regions of 20-235 kb and two chromosome ends in the v1.3.1 assemblies of PAN010 (grandmother), PAN011 (grandfather), PAN027 (mother) and PAN028 (granddaughter), using each person's own reads. This folder holds the differences from v1.3.1, not the assemblies. Contig names, contig order and the number of N bases are unchanged.

## 1. Download v1.3.1

    for s in PAN010 PAN011 PAN027 PAN028
    do
      for h in 1 2
      do
        curl -fLO https://public.gi.ucsc.edu/~mcechova/pedigree/assemblies/v1.3.1/${s}_hap${h}.polished.v1.3.1.fasta
      done
    done

`input_md5.tsv` gives the md5 of each file.

## 2. Make v1.3.2

    for s in PAN010 PAN011 PAN027 PAN028
    do
      for h in 1 2
      do
        bcftools consensus -f ${s}_hap${h}.polished.v1.3.1.fasta ${s}_hap${h}.v1.3.1_to_v1.3.2.vcf.gz > ${s}_hap${h}.polished.v1.3.2.fasta
      done
    done

We ran this for all 8 haplotypes with bcftools 1.21 and checked every contig against the length and M5 (md5 of the upper-case sequence, as `samtools dict` writes it) in `v132_M5.tsv`.

Files, one per haplotype:
- `SAMPLE_hapH.v1.3.1_to_v1.3.2.vcf.gz` (with `.csi`): REF is the v1.3.1 sequence, ALT the v1.3.2 sequence, INFO `SRC` the kind of change (section 3). 71,393 records in all.
- `SAMPLE_hapH.v1.3.1_to_v1.3.2.chain`: UCSC chain from v1.3.1 to v1.3.2 coordinates, to lift annotations with liftOver or CrossMap.

## 3. What we changed

We aligned all reads of each person (Illumina and Element short reads from the cell line, Illumina short reads from blood, PacBio HiFi long reads from blood and ONT duplex long reads from the cell line) to that person's v1.3.1 assembly.
Where the long reads showed a local assembly problem (HiFi depth at most a quarter of the contig median, or clustered HiFi differences), we reassembled the region from the person's HiFi and ONT reads (hifiasm 0.25.0, Flye) and kept the new sequence only when more HiFi and more ONT reads aligned better to it and the Illumina error k-mers (Merqury) did not rise.
We also fixed two chromosome ends (section 4).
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

The `site_check` change is PAN028 haplotype 2 chr18 at 64,200,262 (5 T to 4 T, copy 14 of an 18-copy 44 bp tandem unit): 9 of 9 ONT duplex reads, 45 of 45 short reads and the same copy in PAN027 (mother) and PAN011 (grandfather) carry 4 T.

![Where we changed the sequence](where_we_corrected_v1.3.2.png)

Each change on the v1.3.1 coordinates. Blue: small changes per Mb. Orange: changes > 50 bp. Green: the four regions of 20-235 kb that we replaced with a reassembly. Merqury QV (k = 21, cell-line Illumina reads) rose in all 8 haplotypes:

| sample | haplotype | QV v1.3.1 | QV v1.3.2 | error k-mers v1.3.1 | error k-mers v1.3.2 |
|---|---|---|---|---|---|
| PAN010 | 1 | 56.82 | 57.22 | 131,818 | 120,229 |
| PAN010 | 2 | 57.53 | 57.62 | 112,530 | 110,142 |
| PAN011 | 1 | 59.41 | 59.81 | 72,810 | 66,443 |
| PAN011 | 2 | 57.67 | 58.25 | 104,882 | 91,645 |
| PAN027 | 1 | 59.67 | 60.16 | 68,406 | 61,088 |
| PAN027 | 2 | 60.82 | 60.93 | 52,626 | 51,232 |
| PAN028 | 1 | 58.52 | 60.13 | 89,281 | 61,589 |
| PAN028 | 2 | 57.23 | 59.10 | 120,177 | 78,151 |

With the Element reads and with the blood Illumina reads, v1.3.2 also has fewer error k-mers than v1.3.1 in all 8 haplotypes.

## 4. Chromosome ends

The two largest changes are at chromosome ends (one replaced with a reassembly from long reads, one trimmed):

- **PAN011 (grandfather) haplotype 2, chr9q.** In v1.3.1 the last ~62 kb of this end are a copy of the chr1p end of his haplotype 1 (identical in every 1 kb bin from 3 to 61 kb from the tip). We replaced the last 63,011 bp with 60,307 bp that hifiasm assembled from his HiFi reads. On v1.3.1, 19 of the 23 HiFi reads aligned past the junction have MAPQ 0, on the corrected end 0 of 61. The corrected end matches the chr9q he passed to PAN027 (mother), her haplotype 2, with 14 differences in 300 kb. This error misled us: with the released end, a 20 kb tract near the end of PAN027's paternal chr9q matched PAN011's chr3q (identity 0.9985 in 2 kb windows) better than his chr9q (0.9918), which looked like an exchange between chr9q and chr3q in one generation. With the corrected end, the tract matches PAN011's chr9q in all 10 windows (identity 1.0000) and base for base (20,000 of 20,000 bp), so this chromosome end was inherited unchanged.
- **PAN027 (mother) haplotype 1, chr22q.** We removed a 10,434 bp tail without telomeric repeats beyond the q-arm telomere. It held 5,661 Merqury error k-mers, no HiFi read aligns past the cut, and the ONT reads that align to it match it at 75.5% median identity.

Beyond these two, 491 of the 63,394 changes lie within 500 kb of an end, as many as expected for that much sequence (0.77% of the changes in 0.76% of the sequence). Where short reads map with low confidence, as in much of the subtelomeres, we applied a short-read change only with long-read support. Five 10 kb windows near ends still hold clusters of error k-mers that no reassembly resolved, the largest in the first 10 kb of PAN010 (grandmother) haplotype 2 chrXp (1,256 error k-mers).

The scripts are in `scripts/pedigree/fig5_v131_check/` of this repository (`run_v132.sh` runs the whole correction, `release_v132_README.md` describes it in full).
