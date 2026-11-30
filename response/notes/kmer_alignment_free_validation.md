# Alignment-free validation of subtelomeric sharing by k-mers (replaces the KaryoScope dependency)

Andrea's revision plan called a KaryoScope-based PHR call (`ks_call_phrs.py`, `HKS_human_CHM13_v2`). That
adds an uncited external tool, run from a conda environment on another cluster, whose output is not
committed and does not appear in the manuscript. The scientific content of that caller is only "which
chromosomes does this flank's k-mers occur on", which is computable directly. This note records that
computation and its result.

Referee #3 point 6 asks whether **"PHRs occur on 41 of 48 arms"** depends on the five parameters of the
alignment caller (95% identity, >=5 alignments from >=2 chromosomes, 5 kb windows, 500 kb flank, 4
consecutive failed windows). A k-mer test shares **none** of those parameters, so agreement with it
answers the question structurally rather than by a threshold sweep.

## Method

- Reference: `~/hprcv2/HPRC_r2_assemblies_0.6.1.subset3.extract/chm13v2.0_maskedY_rCRS.fa.PanSN.fa`
  (3.12 Gbp, 25 contigs). CHM13 is used because it is the coordinate system of the manuscript.
- Query: all **19,195** telomere-anchored 500 kb flanks
  (`combined_with_hprcv2.1Mb.telo_500kb_trimmed.fa.gz`, 9.60 Gbp).
- `mash sketch -k 21 -s 100000` on the flanks (165 s), then `mash screen` of the flank sketches against
  each chromosome **streamed as sequence**, so the reference k-mer set is complete and containment is not
  attenuated by sketch sampling.
- Per flank: containment on its **own** chromosome and on each **other** chromosome; the maximum over
  other chromosomes is reported as "best other".

## Result

| quantity | value |
|---|---|
| own-chromosome containment, median | **0.972** |
| best other-chromosome containment, median | **0.207** (q75 0.362, max 0.998) |
| flanks whose best-other exceeds own | **846 / 19,195 = 4.4%** |

**Most shared ends are the obligate ones**, with no alignment, no identity threshold and no window rule:

| arm | median best-other |
|---|---|
| chrY_p | 0.943 |
| chr22_p | 0.909 |
| chr13_p | 0.906 |
| chr15_p | 0.904 |
| chr14_p | 0.893 |
| chr21_p | 0.878 |
| chrY_q | 0.752 |
| chr3_q | 0.461 |

The five acrocentric short arms and Y come first at ~90% of k-mers shared with another chromosome; the
mammalian rDNA/PAR obligation is recovered from k-mer sharing alone.

**The caller's exclusions are confirmed independently.** Ranks (48 = least shared) of the seven arms the
alignment caller found no PHR signal on:

| arm | median best-other | rank |
|---|---|---|
| chr3_p | 0.077 | **48 / 48** |
| chr14_q | 0.087 | 47 |
| chr11_q | 0.089 | 46 |
| chr2_p | 0.097 | 44 |
| chr18_q | 0.109 | 43 |
| chr5_p | 0.136 | 41 |
| chr8_q | 0.189 | 31 |

## Arm-level matrix: k-mers recover the communities

One CHM13 flank per arm, `mash sketch -k 21 -s 20000`, `mash dist` all-vs-all (1,035 pairs):

- **All ten closest arm pairs are within-community**: acrocentric C7 first (chr15_p-chr22_p 0.0064,
  chr15_p-chr21_p 0.0114, chr21_p-chr22_p 0.0133), then C3 (chr19_p-chr3_q 0.0449, chr11_p-chr3_q 0.0456,
  chr11_p-chr19_p 0.0472, chr16_q-chr9_q 0.0607, chr7_p-chr9_q 0.0616), and **chr1_p-chr5_q at 0.0511**
  (C11) - the pair withdrawn as ancestral homology, 7th closest in the genome by k-mers alone.
- Within-community median mash distance **0.107** against between-community **0.184**, ratio **0.58**.

## A discrepancy worth keeping visible

`Spearman(mash distance, graph Jaccard distance) = +0.58` across 741 shared pairs, but Pearson is only
+0.22. The reason is the same one as the dice-versus-identity discussion: graph Jaccard distance is
dominated by coverage and length differences between arm windows, while mash distance measures k-mer
divergence. They agree on **ordering** far better than on magnitude, so k-mers are an independent check of
the grouping, not a replacement for the Jaccard axis.

## What this does not yet do

The arm-count analogue of "41 of 48" needs the **windowed** scan (5 kb windows from the telomere, stop
rule), on terminal sub-windows rather than whole 500 kb flanks - whole-flank medians dilute terminal
sharing with 500 kb of unique sequence, which is why only 8 arms exceed 0.4 here. Sketching the terminal
50 kb of each flank (1 Gbp) and repeating the screen would give that directly, with the sharing threshold
reported at several levels so the referee's concern is visible in the output rather than assumed.
