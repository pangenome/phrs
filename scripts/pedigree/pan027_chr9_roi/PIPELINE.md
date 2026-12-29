# PAN027 v1.3.1-patch1 — chr9 ROI pipeline

Reproducible record of every step run in `/moosefs/farla/december`.
All steps assume:

```bash
cd /moosefs/farla/december
export PATH=/export/local/home/lpignata/miniconda3/envs/genomics/bin:/home/lpignata/.cargo/bin:$PATH
PY=/home/lpignata/miniconda3/bin/python3      # pandas 2.3.3, matplotlib 3.10.7, pymupdf
```

Tools: minimap2 2.30-r1287 · samtools 1.22.1 · bgzip (htslib 1.21) · pigz 2.4 · impg (cargo,
`src/impg.rs:507` requires `cg:Z` on every PAF line) · sweepga/FastGA (`ALNtoPAF`) · pandas 2.3.3.

---

## 1. Build the combined diploid reference (hap1 = `#1`, hap2 = `#2`)

```bash
ASM=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/release_v1.3.1-patch1/assemblies
H1="$ASM/PAN027#1.fa.gz"
H2="$ASM/PAN027#2.fa.gz"

# name safety: no duplicate contig names, identical chromosome sets
cut -f1 "$H1.fai" "$H2.fai" | sort | uniq -d          # must print nothing

pigz -dc -p 8 "$H1" "$H2" | bgzip -@ 8 > PAN027_v131patch1_hap1hap2.fa.gz.part
mv PAN027_v131patch1_hap1hap2.fa.gz.part PAN027_v131patch1_hap1hap2.fa.gz
samtools faidx PAN027_v131patch1_hap1hap2.fa.gz
```

Expected: 46 contigs (`PAN027#1#chr1..22,X` + `PAN027#2#chr1..22,X`), 6,046,249,114 bp, 1.5 GB.
Validate:

```bash
cut -f1 PAN027_v131patch1_hap1hap2.fa.gz.fai > tmp/contig_names.txt
awk -F'\t' '{s+=$2} END{print s}' PAN027_v131patch1_hap1hap2.fa.gz.fai      # 6046249114
grep -c '^PAN027#1#' tmp/contig_names.txt    # 23
grep -c '^PAN027#2#' tmp/contig_names.txt    # 23
samtools faidx PAN027_v131patch1_hap1hap2.fa.gz 'PAN027#2#chr9' | grep -v '^>' | tr -d '\n' | wc -c   # 136216880
```

*Or* run the driver script (adds validation + `.part`/`flock` protection):

```bash
THREADS=8 bash run_pan027_v131patch1.sh ref index
```

---

## 2. minimap2 index

```bash
minimap2 -x map-ont -t 32 -d index/PAN027_v131patch1_hap1hap2.fa.mmi \
    PAN027_v131patch1_hap1hap2.fa.gz
# 46 targets, k15 w10, 101,255,345 distinct minimizers, 13 GB, 111 s, peak RSS 22 GB
```

---

## 3. Align PAN027 ONT reads (SRR37826068) — two passes

Reads: `/moosefs/farla/fastq/SRR37826068.fastq.gz` (49 GB gz, 1,565,811 reads).

**pass 1 → PAF** (for impg / AS comparisons)

```bash
minimap2 --eqx -cx map-ont --secondary=yes -N 50 --cs=long -t 32 \
    index/PAN027_v131patch1_hap1hap2.fa.mmi \
    /moosefs/farla/fastq/SRR37826068.fastq.gz \
  > PAN027_vs_PAN027v131patch1_bothhap.paf
# 4,339,436 records, 192 GB, hap1=2,168,105 / hap2=2,171,331, ~6.2 h on 32 threads
```

**pass 2 → BAM** (for IGV / coverage)

```bash
minimap2 -ax map-ont --eqx --cs=long --MD --secondary=yes -N 50 \
    -R '@RG\tID:SRR37826068\tSM:PAN027\tPL:ONT\tPU:SRR37826068\tLB:lib1' \
    -t 32 index/PAN027_v131patch1_hap1hap2.fa.mmi \
    /moosefs/farla/fastq/SRR37826068.fastq.gz \
  | samtools sort -@ 8 -m 2G -T tmp/sort -o PAN027_vs_PAN027v131patch1_bothhap.bam -
samtools index PAN027_vs_PAN027v131patch1_bothhap.bam
# 4,341,651 records (1,565,811 primary, 12,027... see note), 69 GB, mapped 99.95 %
```

The two passes are independent (same reads, same read-only `.mmi`) and can run as separate jobs:

```bash
sbatch align_pan027_v131patch1.sbatch paf     # or: all / ref / index / bam
sbatch --cpus-per-task=28 align_pan027_v131patch1.sbatch bam
```

Validate:

```bash
samtools quickcheck -v PAN027_vs_PAN027v131patch1_bothhap.bam && echo EOF_OK
samtools view -@ 8 -b -o /dev/null PAN027_vs_PAN027v131patch1_bothhap.bam   # full BGZF CRC pass, exit 0
samtools flagstat PAN027_vs_PAN027v131patch1_bothhap.bam | head -8
samtools idxstats PAN027_vs_PAN027v131patch1_bothhap.bam | awk -F'\t' '{m+=$3} END{print m}'   # 4339436
```

---

## 4. Define the chr9 ROI on the new reference (lifted from v1.1)

Old coordinates: `PAN027.chr9.paternal:136,130,000-136,190,000` (v1.1).

```bash
OLD=/moosefs/farla/PAN027_v11
minimap2 -x asm20 --eqx -c -t 8 index/PAN027_v131patch1_hap1hap2.fa.mmi \
    "$OLD/chr9_roi/chr9p_ROI_136.13-136.19.fa" \
    "$OLD/chr9_roi/chr9m_ortholog_128.85-129.00.fa" \
  > work_roi/liftover_roi.paf
```

Result (0-based half-open): ROI → `PAN027#2#chr9:136,137,730-136,197,731`, ortholog →
`PAN027#1#chr9:128,850,050-129,000,051`, both with 0 indels.

**Proof by md5** (PAF coords are 0-based, samtools faidx is 1-based → +1 on start):

```bash
samtools faidx PAN027_v131patch1_hap1hap2.fa.gz 'PAN027#2#chr9:136137731-136197731' \
  | grep -v '^>' | tr -d '\n' | md5sum        # 0766b41d7b4243b7ac2f2c5e8923c186
grep -v '^>' "$OLD/chr9_roi/chr9p_ROI_136.13-136.19.fa" | tr -d '\n' | md5sum   # same

samtools faidx PAN027_v131patch1_hap1hap2.fa.gz 'PAN027#1#chr9:128850051-129000051' \
  | grep -v '^>' | tr -d '\n' | md5sum        # 19c94ff614bc4701e92ef3e29039af53
```

Extract the two sequences for IGV / comparisons:

```bash
samtools faidx PAN027_v131patch1_hap1hap2.fa.gz 'PAN027#2#chr9:136137731-136197731' > work_roi/roi_hap2_chr9.fa
samtools faidx PAN027_v131patch1_hap1hap2.fa.gz 'PAN027#1#chr9:128850051-129000051' > work_roi/ortholog_hap1_chr9.fa
```

12 bins of 5 kb over the ROI (0-based, feeds `impg similarity -b`):

```bash
awk 'BEGIN{S=136137730; N=12; W=5000;
      for(i=0;i<N;i++) printf "PAN027#2#chr9\t%d\t%d\n", S+i*W, S+i*W+W}' \
  > work_roi/chr9_recreg.5kb.clean.v131p1.bed
```

---

## 5. Collect the reads that touch the ROI

**Pass 1 — region queries (uses the `.bai`):**

```bash
BAM=PAN027_vs_PAN027v131patch1_bothhap.bam
samtools view -@ 4 "$BAM" 'PAN027#2#chr9:136137730-136197731' | cut -f1 | sort -u > work_roi/roi_reads.hap2.txt      # 210
samtools view -@ 4 "$BAM" 'PAN027#1#chr9:128850050-129000051' | cut -f1 | sort -u > work_roi/roi_reads.hap1orth.txt  # 577
cat work_roi/roi_reads.hap2.txt work_roi/roi_reads.hap1orth.txt | sort -u > work_roi/roi_reads.union.txt             # 763
```

**Pass 2 — every alignment of those reads (linear scan of the 69 GB BAM):**

```bash
samtools view -@ 8 -h -N work_roi/roi_reads.union.txt "$BAM" \
  | samtools view -@ 4 -b -o work_roi/roi_all.bam -
samtools index -@ 4 work_roi/roi_all.bam
awk -F'\t' 'NR==FNR{k[$1]=1; next} ($1 in k)' work_roi/roi_reads.union.txt \
    PAN027_vs_PAN027v131patch1_bothhap.paf > work_roi/roi_all.paf
```

Expected `roi_all.bam` / `roi_all.paf`: 13,142 records = 763 primary + 12,027 secondary + 352 supplementary.
Note: secondary records carry `SEQ = *` and `MAPQ = 0` → rank by `AS:i`, never MAPQ.

---

## 6. Keep only primaries that are IN the ROI (the working read set)

```bash
# one primary per read (exclude secondary 0x100 and supplementary 0x800)
samtools view -b -F 0x900 work_roi/roi_all.bam > tmp/read_primaries_all.bam
samtools view tmp/read_primaries_all.bam > tmp/read_primaries_all.paf        # 763

# then keep those whose target span overlaps the ROI  (0-based half-open)
awk -F'\t' '$6=="PAN027#2#chr9" && $8<136197731 && $9>136137730' \
    tmp/read_primaries_all.paf > work_roi/roi_primary_atROI.paf               # 23

cut -f1 work_roi/roi_primary_atROI.paf | sort -u > work_roi/roi_reads.primaryAtROI.txt
samtools view -b -N work_roi/roi_reads.primaryAtROI.txt -o work_roi/roi_primary_atROI.bam "$BAM"
samtools index work_roi/roi_primary_atROI.bam
samtools fasta work_roi/roi_primary_atROI.bam > work_roi/roi_primary_atROI.reads.fa
```

Expected: 23 records/reads, all with `cg:Z`, 881,052 bp, 7–10 reads per 5 kb bin.
Other primary subsets (`roi_primary_plus_supp.*`, `roi_supplementary_only.*`) were exploratory and removed.

---

## 7. Contig-vs-contig PAF with CIGAR (parents × PAN027, chr3 + chr9)

Produced upstream with sweepga/FastGA and converted with `ALNtoPAF -m` (M-style CIGAR;
impg accepts `M`, see `src/impg.rs:2908`):

```bash
SRC=/moosefs/farla/december/sweepga_chr3_chr9/raw_paf/fastga_native_with_cigar.paf.gz
pigz -dc -p 8 "$SRC" > combined/fastga_native_with_cigar.paf      # 1,044,408 lines, 6.5 GB
```

Combine with the ROI read primaries — this is the file impg consumes:

```bash
cat work_roi/roi_primary_atROI.paf combined/fastga_native_with_cigar.paf > combined/impg_ready.paf
```

Preflight (must be all zeros / zero):

```bash
awk -F'\t' '{if($0 !~ /\tcg:Z:/) b++} END{print b+0}' combined/impg_ready.paf        # 0
cut -f1 combined/impg_ready.paf | sort -u | wc -l                                   # 35 = 12 contigs + 23 reads
cut -f6 combined/impg_ready.paf | sort -u | wc -l                                   # 12 contigs
```

Sequence files for impg must cover **all 35 query names** exactly:
`chr3_chr9_extracted/chr3_chr9_6haplotypes.fa` (12 contigs) + `work_roi/roi_primary_atROI.reads.fa` (23 reads).

---

## 8. `impg similarity` per 5 kb ROI bin

```bash
impg similarity \
  -a combined/impg_ready.paf \
  -b work_roi/chr9_recreg.5kb.clean.v131p1.bed \
  --sequence-files chr3_chr9_extracted/chr3_chr9_6haplotypes.fa \
                   work_roi/roi_primary_atROI.reads.fa \
  --gfa-engine poa \
  --no-merge \
  > lastass_primreads.similarity.tsv
```

`--gfa-engine poa` is **mandatory** (seqwish/pggb are not implemented for `similarity`);
`--no-merge` reports every collected interval (without it, rows drop 12,061 → 4,857 by de-duplication).
Output: 12,061 rows, 12 bins, parents `PAN010#1/#2`, `PAN011#1/#2` (chr9 and chr3).

---

## 9. Table of "how similar is each chunk to which parent" (8 references)

```bash
python3 /moosefs/farla/extract_similarity.py \
  -i lastass_primreads.similarity.tsv \
  -r 'PAN010#1#chr9' 'PAN010#2#chr9' 'PAN011#1#chr9' 'PAN011#2#chr9' \
     'PAN010#1#chr3' 'PAN010#2#chr3' 'PAN011#1#chr3' 'PAN011#2#chr3' \
  -o ASS_pat_primary_reads_vs_parents.v131p1.tsv
# 147 rows (99 read chunks + 48 PAN027 chunks), 14 columns
```

`*.filtered.tsv` in the old workflow was a byte-identical copy of this table (no-op here:
the extractor already writes `NA`, never `0.0`).

---

## 10. Figures

**Reference figure (as before):**

```bash
python3 /moosefs/farla/viz_optimized.py ASS_pat_primary_reads_vs_parents.v131p1.tsv \
    plots/primreads_vs_parents.v131p1_t001 \
    --log-transform --threshold 0.001
# --threshold 0.001 is required: with the default 0.1, 136/138 chunks become "Multiple"
```

**Tuned figure** (assemblies first, then reads by position; full parent names; no `[pos:]`
in labels; numeric legend; tighter layout) — local copy of the same script:

```bash
$PY viz_merged_roi.py ASS_pat_primary_reads_vs_parents.v131p1.tsv \
    plots/primreads_vs_parents.v131p1_tuned \
    --log-transform --threshold 0.001
```

Each run writes `_merged_position_similarity_log.pdf`, `_stretch_visualization.pdf`,
`_stretch_summary.txt`, `_annotated_chunks.txt`, `_visualization_summary.txt`, `_processed.txt`.

Rasterise a PDF page for inspection:

```bash
$PY -c "import pymupdf; d=pymupdf.open('plots/primreads_vs_parents.v131p1_tuned_merged_position_similarity_log.pdf'); \
        d[0].get_pixmap(dpi=150).save('/tmp/page.png')"
```

---

## QC numbers worth remembering

| quantity | value |
|---|---|
| combined reference | 46 contigs, 6,046,249,114 bp, 0 duplicate names |
| ROI md5 (60,001 bp) | `0766b41d7b4243b7ac2f2c5e8923c186` = v1.1 ROI sequence, +7,731 bp shift |
| ortholog md5 (150,001 bp) | `19c94ff614bc4701e92ef3e29039af53` |
| reads touching ROI / ortholog / union | 210 / 577 / 763 |
| all alignments of those reads | 13,142 (763 primary, 12,027 secondary, 352 supplementary) |
| ROI primaries | 23 reads, 881,052 bp |
| pass-1 PAF vs pass-2 BAM | 4,339,436 vs 4,341,651 records, mapped 99.95 % |
| impg similarity | 12,061 rows, 12 bins × 5 kb |
| extract table | 147 rows, 8 parent columns |

---

## Caveats that matter for interpretation

1. **`#` in contig names.** `PAN027#1#chr1` etc. — always quote paths/regions
   (`'PAN027#2#chr9:136137731-136197731'`); `zsh` with `EXTENDED_GLOB` treats `#` as an operator.
   Anything that splits names on `.` (old `*.maternal`/`*.paternal` code) silently returns nothing.
2. **Nothing from v1.1 is reusable** — not the `.mmi`, not the ROI coordinates, not the
   ranking outputs (v1.1 `.maternal/.paternal` never equals `#1/#2`).
3. **5 kb k-mer Jaccard cannot separate these haplotypes.** The chr3 paralog differs from the
   chr9 ROI by 44 mismatches in 60 kb (99.93 %); the four chr9 copies are 99.95–100 % identical.
   Measured per-cell margins are ≤0.019 (median 0.0008), so `Multiple` is the honest answer in
   most cells (79/138 in the v1.1 run, 84/147 here).
4. **Coverage, not identity, is the real discriminator in this ROI.** Base-level alignment of
   the ROI against all 12 contigs:

   | group | coverage | blocks | identity |
   |---|---|---|---|
   | hap2 chr9 (`PAN010#2`, `PAN011#2`) | full 60 kb | 1 | 99.95–100 % |
   | all chr3 copies | full 60 kb | 1 | 99.80–99.93 % |
   | hap1 chr9 (`PAN010#1`, `PAN011#1`, `PAN027#1`) | ~31–38 kb | 28–53 fragments (largest 15.6 kb) | 97.1–97.6 % |

   To reproduce that check:

   ```bash
   minimap2 -x asm20 --eqx -c --secondary=yes -N 50 -t 8 \
       chr3_chr9_extracted/chr3_chr9_6haplotypes.fa work_roi/roi_hap2_chr9.fa > tmp/roi_vs_parents_all.paf
   ```

5. **Similarity values are length dependent.** A 190 bp read fragment vs a 5 kb window scores
   ≈0.12 even at 100 % identity. Filter or compare like-for-like:
   `|len_a − len_b| / max(len_a, len_b) < 0.05` keeps 3,321 of 5,217 read rows (mean 0.907).
   Sub-4 kb read chunks are not comparable; ≥4 kb chunks reach ≥0.9 in 71 % of cases.
6. **`impg similarity` panics without `cg:Z`** (`src/impg.rs:507`) — the 1,044,408-line FastGA PAF
   must be the `ALNtoPAF`-converted one, not the coordinate-only `fastga_native.paf.gz`.
