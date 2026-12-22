# Materials and methods — draft paragraph

**Parental haplotype similarity of the PAN027 chr9 region of interest**

Analyses were performed on release v1.3.1-patch1 of the HPRC pedigree assemblies. The two
haplotypes of the child (PAN027, `PAN027#1` and `PAN027#2`) were concatenated in the order
given and recompressed as a single BGZF file (pigz 2.4, bgzip/htslib 1.21), yielding a diploid
reference of 46 contigs (6,046,249,114 bp) indexed with `samtools faidx`. Oxford Nanopore reads
for PAN027 (SRA accession SRR37826068; 1,565,811 reads) were aligned with minimap2 2.30-r1287
using the `map-ont` preset, retaining up to 50 secondary alignments (`--secondary=yes -N 50`)
and full base-level CIGAR and `cs` tags (`--eqx --cs=long`); a single alignment was run twice,
once in PAF mode (`-cx`) and once in SAM mode (`-ax --MD`) with a read group (`SM:PAN027`,
`PL:ONT`), the latter sorted and indexed with samtools 1.22.1.

A 60,001 bp region of interest (ROI) on the child's haplotype-2 chr9
(`PAN027#2#chr9:136,137,731-136,197,731`) and its orthologous 150,001 bp window on
haplotype-1 chr9 were defined by lifting the coordinates used in the previous release with
`minimap2 -x asm20`; both windows were verified to be sequence-identical (md5) to the
corresponding v1.1 intervals prior to analysis. Reads were considered associated with the ROI
if any alignment overlapped either window (210 and 577 reads, 763 in union); all alignments of
these reads were then retrieved by a single pass over the coordinate-sorted BAM
(`samtools view -N`), and the primary alignment of each read (flagged `0x100`/`0x800`
excluded) whose target span overlapped the ROI was retained, giving 23 reads (881,052 bp;
7–10 reads per 5 kb bin).

Chunk-wise similarity between the ROI and the eight parental haplotypes (PAN010 and PAN011,
each with two haplotypes, considering both the chr9 copies and the paralogous chr3 copies) was
computed with `impg similarity` (poa graph engine, `--no-merge`) on a combined alignment file
containing whole-contig alignments of the six chr3/chr9 parental contigs generated with
sweepga/FastGA and converted to PAF with CIGAR strings (`ALNtoPAF -m`), together with the
23 ROI read alignments. The ROI was tiled into twelve 5 kb bins, and per-bin k-mer Jaccard
similarities were extracted into a per-sequence, per-parent table (147 chunks × 8 reference
columns). Because the two haplotypes of a parent, and the chr9 and chr3 paralogues, differ by
only 0.05–0.2 % over this interval, parental assignments were additionally evaluated at base
level by aligning the ROI against all twelve contigs (`minimap2 -x asm20 --eqx -c`), and
per-bin identity was reported together with the aligned fraction of each bin, so that bins
without a comparable parental copy were distinguished from bins of low similarity. Figures
showing similarity along the ROI were produced from these tables with matplotlib 3.10.7 after
a −log10(1 − s) transformation of the Jaccard values, with parental assignments classed as
ambiguous where two haplotypes fell within 0.001 of the maximum similarity.

# Notes for the authors

- Software versions stated were those actually used: minimap2 2.30-r1287, samtools 1.22.1,
  htslib 1.21, pigz 2.4, impg (git, poa engine), sweepga/FastGA, matplotlib 3.10.7, pandas 2.3.3.
- If the chr3 copies are better described as "paralogous copies of the ROI segment" in your
  narrative, the wording above already supports it; adjust the framing as needed.
- The base-level validation sentence can be dropped if you prefer to report only the k-mer
  similarity, but keep the aligned-fraction caveat: without it, low Jaccard values at fragment
  edges are easily misread as dissimilarity.
- The previous-release ROI coordinates are `PAN027.chr9.paternal:136,130,000-136,190,000`
  (v1.1), which map to `PAN027#2#chr9:136,137,730-136,197,731` in 0-based coordinates.
