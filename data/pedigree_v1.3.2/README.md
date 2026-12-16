# WashU pedigree assemblies v1.3.2

v1.3.2 corrects base errors and small insertions and deletions in the v1.3.1 assemblies of PAN010 (grandmother), PAN011 (grandfather), PAN027 (mother) and PAN028 (granddaughter), using each person's own reads. This folder holds the differences from v1.3.1, not the assemblies. Contig names, contig order and the number of N bases are unchanged.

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
- `SAMPLE_hapH.v1.3.1_to_v1.3.2.vcf.gz` (with `.csi`): REF is the v1.3.1 sequence, ALT the v1.3.2 sequence, INFO `SRC` the kind of change (`local_reassembly` marks the regions reassembled from long reads, section 3). 71,392 records in all.
- `SAMPLE_hapH.v1.3.1_to_v1.3.2.chain`: UCSC chain from v1.3.1 to v1.3.2 coordinates, to lift annotations with liftOver or CrossMap.

## 3. What we changed

We used each person's own reads (Illumina and Element from the cell line, Illumina, PacBio HiFi and ONT duplex from blood). We aligned all reads to v1.3.1, reassembled some regions from the long reads and corrected others with DeepVariant calls:

1. Local reassemblies of regions flagged by the HiFi reads, applied when more HiFi and more ONT reads aligned better to the new sequence and the Illumina error k-mers did not rise, including two chromosome ends (311 changes).
2. Changes that Illumina and Element both call homozygous (GQ >= 20, normal depth, outside the IG, TR and HLA loci) and the blood Illumina reads confirm, outside repeats also the long reads (6,446 changes).
3. Repeats where the person carries two lengths and the assembly neither: each haplotype got the length its sister haplotype lacks, when the Element reads support both (48,088 changes).
4. PAN027 and PAN028: heterozygous repeat lengths phased by the copy inherited from the parent (7,004 changes).
5. Changes that HiFi and ONT duplex both call homozygous and that do not raise the Merqury error k-mers (1,081 changes).
6. Four local reassemblies from HiFi and ONT reads, where the reads align better and the Illumina error k-mers fall: PAN028 haplotype 2 chrX (195 kb) and chr19 (235 kb), PAN011 haplotype 2 chr4 (57 kb), PAN010 haplotype 2 chr19 (20 kb).
7. Repeat lengths the blood reads are too few to confirm, applied where a relative who inherited the same copy carries the new length in their own assembly and reads (324 changes).
8. We repeated the short-read step on the corrected assemblies until no correctable candidate was left (135 changes).

In all, 63,393 changes: PAN010 10,700, PAN011 25,391, PAN027 3,442, PAN028 23,860.

![Where we changed the sequence](where_we_corrected_v1.3.2.png)

Each change on the v1.3.1 coordinates. Blue: small changes per Mb. Orange: changes > 50 bp. Green: reassembled regions. Merqury QV (k = 21, cell-line Illumina reads) rose in all 8 haplotypes:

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

The two largest changes are at chromosome ends (both reassembled from long reads, section 3):

- **PAN011 (grandfather) haplotype 2, chr9q.** In v1.3.1 the last ~62 kb of this end are a copy of the chr1p end of his haplotype 1 (identical in every 1 kb bin from 3 to 61 kb from the tip). We replaced the last 63,011 bp with 60,307 bp that hifiasm assembled from his HiFi reads. On v1.3.1, 19 of the 23 HiFi reads aligned past the junction have MAPQ 0, on the corrected end 0 of 61. The corrected end matches the chr9q he passed to PAN027 (mother), her haplotype 2, with 14 differences in 300 kb. This error misled us: with the released end, a 20 kb tract near the end of PAN027's paternal chr9q matched PAN011's chr3q (identity 0.9985 in 2 kb windows) better than his chr9q (0.9918), which looked like an exchange between chr9q and chr3q in one generation. With the corrected end, the tract matches PAN011's chr9q in all 10 windows (identity 1.0000) and base for base (20,000 of 20,000 bp), so this chromosome end was inherited unchanged.
- **PAN027 (mother) haplotype 1, chr22q.** We removed a 10,434 bp tail without telomeric repeats beyond the q-arm telomere. It held 5,661 Merqury error k-mers, no HiFi read aligns past the cut, and the ONT reads that align to it match it at 75.5% median identity.

Beyond these two, 491 of the 63,393 changes lie within 500 kb of an end, as many as expected for that much sequence (0.77% of the changes in 0.76% of the sequence). Where short reads map with low confidence, as in much of the subtelomeres, we applied a short-read change only with long-read support. Five 10 kb windows near ends still hold clusters of error k-mers that no reassembly resolved, the largest in the first 10 kb of PAN010 (grandmother) haplotype 2 chrXp (1,256 error k-mers).

The scripts are in `scripts/pedigree/fig5_v131_check/` of this repository (`run_v132.sh` runs the whole correction, `release_v132_README.md` describes it in full).
