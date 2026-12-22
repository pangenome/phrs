# PAN027 chr9 ROI — similarity to parental haplotypes (v1.3.1-patch1)

Chunk-wise k-mer similarity between a 60 kb region of interest on the child's chr9
haplotype 2 and the eight parental haplotypes of PAN010 and PAN011 (two haplotypes each,
chr9 copies and paralogous chr3 copies).

Two renderings of the same data are provided; they differ **only** in how the colour is
computed (see "The two figures" below).

## Key numbers

| | |
|---|---|
| Assembly release | HPRC pedigree, v1.3.1-patch1 |
| Child | PAN027 (`PAN027#1` = hap1, `PAN027#2` = hap2) |
| Combined reference | 46 contigs, 6,046,249,114 bp |
| Reads | ONT, SRR37826068; 1,565,811 primary alignments, 99.95 % mapped |
| ROI | `PAN027#2#chr9:136,137,731-136,197,731` (60,001 bp, 1-based) |
| Orthologous window | `PAN027#1#chr9:128,850,051-129,000,051` (150,001 bp) |
| Reads overlapping ROI / ortholog / union | 210 / 577 / 763 |
| ROI primary alignments used | 23 reads, 881,052 bp |
| Bins | 12 × 5 kb |

The ROI sequence is identical to the interval analysed in the previous release
(md5 `0766b41d7b4243b7ac2f2c5e8923c186`), shifted by +7,731 bp
(v1.1 `PAN027.chr9.paternal:136,130,000-136,190,000`).

## How to read either figure

* **Rows** — the 4 PAN027 haplotypes on top, then the 23 ROI primary reads ordered by their
  position on the ROI. Each sequence occupies one band, which is subdivided into **8 strips,
  one per parental haplotype**, always in the same order: `PAN010#1#chr9`, `PAN010#2#chr9`,
  `PAN011#1#chr9`, `PAN011#2#chr9`, then the chr3 copies `PAN010#1#chr3 … PAN011#2#chr3`.
* **Columns** — the 12 chunks of 5 kb, labelled with their coordinates on `PAN027#2#chr9`.
  A blank (white) cell means that no comparison exists for that sequence/parent/chunk.
* **Numbers beside each parental name** — `mean` and `bins covered`, e.g. `0.31  5/12`.
  The mean is computed per chunk (best fragment in that chunk), then averaged over the
  **12 chunks with uncovered chunks counted as 0**; the coverage `n/12` says how many chunks
  had any comparison at all. It is therefore a coverage-weighted identity: a parent that
  explains only part of a sequence scores low, and the coverage shows why. Uncovered chunks
  are informative — no alignment means that parent has no corresponding sequence there.
  `--missing skip` switches to identity-over-covered-chunks (not comparable across parents,
  since the denominators differ).

## The two figures

### `fig_chr9_roi_similarity_parents_relative`

![relative colour](figures/fig_chr9_roi_similarity_parents_relative.png)

Colour ranks the eight parents **against each other within each chunk**: yellow = least
similar of the eight for that chunk, dark purple = most similar. The colourbar reports the
observed similarity range.

Use it to see *which* parental haplotype each chunk resembles, which is what the panels are
for. Caveat: because the scale is per chunk, colours are **not comparable between chunks**,
and small differences use the whole palette — 0.592 vs 0.596 appears as yellow vs dark
purple.

### `fig_chr9_roi_similarity_parents_absolute`

![absolute colour](figures/fig_chr9_roi_similarity_parents_absolute.png)

Colour is the similarity itself, on a 0.90–1.00 scale: equal colours mean equal similarity,
and everything below 0.90 is yellow. Nothing is rescaled per chunk, so a colour difference
can be read as a real difference.

Use it when the claim matters — e.g. that the chr3 copies are no closer to the ROI than the
chr9 copies. The price is contrast: most values sit above 0.95 and large parts of the panel
are uniformly dark.

## Contents

```
figures/fig_chr9_roi_similarity_parents_relative.{pdf,png}   colour relative to the 8 parents
figures/fig_chr9_roi_similarity_parents_absolute.{pdf,png}   colour = absolute similarity
tables/ASS_pat_primary_reads_vs_parents.v131p1.tsv           per-chunk similarity to the 8 parents
plot_figure.py                                       recreates both figures from that table
METHODS.md                                                   materials-and-methods paragraph
PIPELINE.md                                                  full workflow, every command line
```

## Regenerate the figures

```bash
T=tables/ASS_pat_primary_reads_vs_parents.v131p1.tsv

# colour relative to the 8 parents of each chunk (default)
python3 plot_figure.py $T out/fig_relative

# colour = absolute similarity, zoomed to 0.90-1.00
python3 plot_figure.py $T out/fig_absolute --color absolute --vmin 0.90 --vmax 1.00
```

The full pipeline (reference build → read alignment → ROI extraction → `impg similarity`)
is documented command by command in `PIPELINE.md`. It needs the large intermediates
(combined reference, minimap2 index, PAF and BAM — about 260 GB), which are not distributed
here.

## Relation to the withdrawn chr9q<->chr3q claim

This comparison uses the released v1.3.1-patch1 assemblies. The terminal ~150 kb of
`PAN011#2#chr9` (133,594,275-133,744,561), which is the region that matches this ROI at
100 %, lies inside the `MISJOIN` reported by the release QC (133,673,490-133,686,589) and is
withdrawn as an artefact in `end-to-end-report/report/14_pedigree_recombination.md`. The
numbers here therefore describe the *released* assemblies only and carry no claim about
ectopic exchange; see `PIPELINE.md` for the interval used.

## Interpret with care

The parental haplotypes are nearly identical over this interval: the chr3 paralogues differ
from the ROI by 44 mismatches in 60 kb (99.93 %), and the four chr9 copies are 99.95–100 %
identical. Per-chunk k-mer similarity therefore resolves few assignments (84 of 147 chunks are
ambiguous within 0.001). What does separate the parents is coverage: on the hap1 chr9 copies
the ROI aligns in 28–53 fragments of at most 15.6 kb at 97.1–97.6 % identity, whereas hap2 chr9
and the chr3 copies align intact as a single 60 kb block. Low similarity values at fragment
edges are a length effect — a 190 bp fragment against a 5 kb window scores ≈0.12 even at
100 % identity — not evidence of dissimilarity.
