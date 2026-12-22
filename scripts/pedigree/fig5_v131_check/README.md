# fig5_v131_check: the 9q/3q call in the pedigree figure and the PAN011 chr9q assembly

Names: PAN011 (grandfather), PAN010 (grandmother), PAN027 (mother, `PAN027#2` is her paternal copy, from PAN011), PAN028 (granddaughter), as in `PEDIGREE_NAMING.md`.
"Fig. 5" below is the pedigree figure of the first submission, which is Extended Data Fig. 7 in the revision.

## Revision (2026-12-18)

The sections after this one record the checks on release v1.1 that found the two candidates. The revision uses the corrected release v1.3.2, built from v1.3.1, and these scripts:

| file | what it does |
|---|---|
| `run_v132.sh`, `make_v132_package.sh` | corrected assemblies of the four individuals and the v1.3.2 release package |
| `p1/run_p1.sh` (step map `p1/steps.tsv`) | direct-alignment scan of the three transmissions on v1.3.2 in 2 Mb pieces, superseded by `wholecmp/` |
| `cenfix/` (README there) | centromere mask of the scan, taken from each assembly's own cenSat annotation |
| `wholecmp/` (README there) | the scan of the paper on whole chromosomes with the 10:10 filter, the comparison of every run with the inherited copy, the second scan without a mapping filter, the implanted exchanges, the released v1.3.1 paternal scan and the permuted parent-child pairs |
| `check9q.sh` | chr9q end on v1.3.2: the PAN011 haplotype 2 end before and after correction, the PAN027 paternal tract on it, and the former copy of the PAN011 chr1p end |
| `margins/margins.py`, `margins/plot_margins.R` | genome-wide identity-margin distribution (Methods, Response Figure 2); the paper numbers are in `wholecmp/margins/` |

Coordinates are 1-based. "v1.1" and "v1.3.1" are the two WashU assembly releases; the Fig. 5 calls use v1.1.
Data, BAMs and outputs are on octopus in `/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131` (below: `$D`).

## Result

The 9q/3q signal in Fig. 5B comes from an error in the PAN011 assembly. The error is the same in v1.1 and v1.3.1.

1. The last 61,919 bp of PAN011 chr9 haplotype 2 (`PAN011#2#chr9`, v1.1 133,682,643-133,744,561; v1.3.1 133,683,117-133,745,035) is a copy of PAN011 chr1 haplotype 1 positions 8-61,926 (minus strand, 12 differences, minimap2 asm5).
2. The 20 kb Fig. 5 tract on PAN011 chr9 h2 (v1.1 133,702,042-133,722,041; v1.3.1 133,702,516-133,722,515) is identical letter by letter to the reverse complement of PAN011 chr1 h1 22,528-42,527 (md5 prefix `e075205bcb5e`, both versions).
3. PAN011 ONT reads (7 runs) disagree with the PAN011 assembly at 106 positions in the last 330 kb of chr9q h2 (v1.3.1: 97), all inside the copied block. PAN027 reads on the PAN011 assembly disagree at 185 positions (v1.3.1: 190) from 60 kb before the tract to the chromosome end. On PAN027 paternal chr9q, PAN011 reads and PAN027 reads disagree at 0 positions. A position counts when at least 3 MAPQ >= 20 reads show a base and at least 80% of them share one base that is not the assembly base.
4. Read depth (all PAN011 reads) is 16 on the copied block of chr9q h2 and 73 at 100-200 kb before it. On chr1p h1 the copied zone has 60 against 85 at 162-262 kb. 16 + 60 = 76: the genome has one copy of this sequence, on chr1p.
5. v1.1 release QC: HiFi flagger calls Dup on chr9 h2 133,680,000-133,744,561 and on chr1 h1 0-48,000; nucflag calls MISJOIN on chr9 h2 133,673,490-133,686,589 (the start of the block). ONT flagger has no call on the chr9 h2 end.
6. PAN010 carries the same chr3q-like module on one chr9q: the PAN027 paternal tract matches PAN010 chr9 h2 136,943,156-136,963,149 at 0.9988 over 20,001 bp. Three PAN010 reads with MAPQ 60 (270-297 kb) start 15.3-43.5 kb before the chr3q homology on PAN027 paternal chr9q, reach the chr9 end and carry the chr9-type base at 75-78 tract sites.

Reading: PAN011's real chr9q h2 end is the sequence that PAN027 paternal carries. The drop of identity to PAN011 chr9q in Fig. 5B compares PAN027 paternal with the chr1p copy in the PAN011 assembly. The chr9q end is an inherited haplotype that also occurs in PAN010, not an exchange in this meiosis.

About `response/notes/9q3q_locus_full_report.md` section 13 (commit 8fbb742): the statement "zero chr1p alignment inside the module" does not hold, see point 2. Its read re-assignment (59 of 90 reads prefer "hap2 as assembled") has no chr1p h1 candidate, and chr1p h1 is identical to the assembled hap2 end, so a read from chr1p also prefers "hap2 as assembled".

## Patched PAN011 assembly, v1.1

`patch_dad_chr9.sbatch` replaces the end of `PAN011#2#chr9` with a sequence built only from PAN011 ONT reads. Files are in `patch_v11/`; the patched haplotype and the Fig. 5 inputs are on octopus in `$D/patch_v11/`.

Method:

1. Anchor. minimap2 asm5 of the last 400 kb of PAN011 chr9 h2 against the last 400 kb of PAN027 paternal chr9. The anchor is the end of the last exact match of at least 10 kb before the nucflag MISJOIN start (133,673,490). Result: PAN011 1-133,673,490 is kept; the exact match that ends there is 46,105 bp; it continues on PAN027 paternal from 136,139,447.
2. Reads. PAN011 reads from the 7 PAN011-on-PAN027 cross BAMs (`ont/SRR*.PAN011.onPAN027.v11.bam`), MAPQ >= 20, no secondary, over PAN027 paternal chr9 136,139,447-136,209,149: 134 reads, depth min 19, median 100, max 112.
3. Consensus. `samtools consensus -m simple -c 0.6 -d 5 -H 1.0 --min-MQ 20` over that region. PAN027 paternal is only the frame: every base comes from PAN011 reads. The first pass gave 69,687 bp with 93 N (positions where fewer than 60% of the reads agree).
4. Fill. `patch_read_check.sbatch` maps 2,951 PAN011 reads (primary records over PAN011 chr9q h2, chr1p h1, chr3q h1 and h2, and PAN027 paternal chr9q) to the full PAN011 diploid with the patch (minimap2 map-ont, `-I 8G`). At each of the 93 N, at least 3 MAPQ >= 20 reads show a base and at least 80% of them agree; the patch takes that base. Final segment: 69,687 bp, 0 N.

Result (`patch_v11/patch.v11.tsv`, `patch_v11/patch_vs_refs.v11.tsv`):

| item | value |
|---|---|
| replaced | `PAN011#2#chr9` 133,673,491-133,744,561 (71,071 bp) |
| new chr9 h2 length | 133,743,177 bp (was 133,744,561) |
| segment md5 | `159970f65d7b7af57a67345f45b66abb` |
| patched chr9 md5 | `771cf29c513486519037008ef5d4f264` |
| segment vs PAN027 paternal chr9q (136,139,447-136,209,149) | 4 SNV, 19 deletions (22 bp), 4 insertions (6 bp); the 4 SNV are at 136,203,675-136,205,883, in the last 5.5 kb |
| segment vs old PAN011 end | 286 SNV, 26 deletions, 22 insertions over 64,700 bp |
| segment vs PAN011 chr1p h1 | 286 SNV, 24 deletions, 21 insertions over 64,938 bp |

Read check (`patch_v11/read_check.v11.tsv`, same 2,951 reads on both assemblies, MAPQ >= 20, the 80% rule above):

| PAN011 reads on | wrong positions, chr9q h2 end | depth, chr9q h2 end / 100-200 kb before | wrong positions, chr1p h1 8-61,926 | depth, chr1p copy / 162-262 kb |
|---|---|---|---|---|
| original PAN011 v1.1 | 57 | 17 / 72 | 0 | 56 / 83 |
| patched PAN011 v1.1 | 0 | 77 / 72 | 0 | 67 / 83 |

The patched end is what the PAN011 reads support. The open test is the Fig. 5 alignment on the patched assembly: if the 9q/3q call comes from the assembly error, the PAN027pat 10:10 alignment on the patched PAN011 must give PAN027 paternal chr9q its best match on PAN011 chr9q.

In Run B (original v1.1), `fig5_patch_compare.sh` gives an interchromosomal winner (PAN011 h2 chr3) in 10 of the 10 tract windows (136,168,000-136,188,000), with same-chromosome minus interchromosomal identity from -0.021347 to -0.000250.

Fig. 5 steps 4-7 on the patched PAN011 (`patch_v11/fig5_patch_compare.v11.tsv`, FastGA 8:11:20, steps 5-7 0:11:05, 1,453,756 raw PAF lines against 1,453,788 in Run B): in the same 10 tract windows an interchromosomal winner remains in 2 of 10 (PAN027 paternal 136,166,000 and 136,168,000, margins -0.000500 and -0.000250, both at identity 1.0000 to PAN011 chr3 and 0.9995-0.99975 to PAN011 chr9). Outside the tract, in the 26 windows from 136,138,000 to the chromosome end, interchromosomal winners fall from 17 to 3. In the 10 tract windows the same-chromosome match to PAN011 chr9 h2 now has identity 0.999250-1.000000 (Run B: 0.978153-0.998250).

Fig. 5C redrawn from the class winners with `submission/scripts/figures/fig5_ribbon_plotter.py` (same cropping as `fig5_panels_rebuild.sh`; no color restyling, so it differs from `submission/fig/MainFigures/Fig5C_paternal.png`):

| file | content |
|---|---|
| `patch_v11/Fig5C_paternal.patched_v11.png` (+ `.svg`) | PAN027 paternal against PAN011 h1 and the patched h2 |
| `patch_v11/Fig5C_paternal.original_v11.png` (+ `.svg`) | same from Run B (original v1.1) |
| `patch_v11/fig5_runs.{patched,original}_v11.tsv` | drawn runs (1,758 and 1,778 segments; 51 and 52 drawn runs) |

The only drawn run that disappears on the patched assembly is `chr9_run0054`, PAN027#2#chr9 136,168,000-136,188,000 (20,000 bp, 10 windows, donor PAN011 h2 chr3, same identity 0.991935, interchromosomal identity 0.998775). No run is added. What remains: PAR1 chrX~chrY, the chr5q~chr1p run (28 kb, h2), and acrocentric runs.

## The chr5q~chr1p call and the FastGA seed cutoff

The v1.1 call of the PAN027 paternal chr5 end to PAN011 chr1p is not an assembly error. The PAN027 paternal chr5 tract matches PAN011 h2 chr5 at 48 diagnostic sites against 1 for chr1 (64 of 65 over all diagnostic sites), and PAN011 ONT reads agree at 33 of 33 sites.

In v1.1 the FastGA chain of `PAN027#2#chr5` (182,149,871 bp) on PAN011 h2_chr5 ends at 181,298,272 with `-f32`, the value used by Fig. 5. The v1.3.1 chain (query 182,149,890 bp) reaches 182,144,260 at `-f32`. FastGA alone, without sweepga, stops at the same place.

`fastga_chr5_f.sbatch` runs FastGA alone on this query against the v1.1 joint target at one `-f`. Results in `fastga_chr5_f.summary.tsv`:

| version | `-f` | seconds | PAF lines | chain end in query |
|---|---|---|---|---|
| v1.1 | 32 | 1,267 | 67,970 | 181,298,272 |
| v1.1 | 48 | 1,688 | 118,991 | 182,144,241 |
| v1.1 | 64 | 1,998 | 174,835 | 182,144,241 |
| v1.1 | 96 | 1,730 | 304,838 | 182,144,241 |
| v1.1 | 128 | 2,043 | 444,012 | 182,144,241 |
| v1.1 | 192 | 2,800 | 724,699 | 182,144,241 |
| v1.1 | 255 | 4,778 | 990,603 | 182,144,241 |
| v1.3.1 | 32 | 1,267 | 67,859 | 182,144,260 |
| v1.3.1 | 255 | 4,829 | 990,463 | 182,144,260 |

The stop lies between `-f33` and `-f48` (36, 40 and 44 were not run). FastGA drops k-mers with 32 or more target positions at `-f32` (`FastGA.c`, `freq >= FREQ`). That the cause is seed loss in the duplicated subtelomere is inferred, the k-mer counts were not measured. That the missing h2_chr5 candidate produces the chr1p winner is also inferred.

Fig. 5 steps 4-7 are rerun at `-f48` and `-f96` for v1.1, v1.3.1 and the patched PAN011 v1.1 with `fig5_f_submit.sh` (jobs 2871656-2871683, outputs `fig5_f48/` and `fig5_f96/` on the cluster). `fig5_align_f.sbatch` stops when a query contig of at least 10 Mb has an aligned union below 50%. 26 of the 28 jobs completed. 2871680 (`f96-v131_PAN028mat-aln`) FAILED with exit code 1 and its dependent 2871681 (`f96-v131_PAN028mat-sim`) was cancelled, so the v1.3.1 PAN028 maternal scan at `-f96` has no output. The run comparison is in `fig5_f48/runs_check/` on the cluster, and `fig5_f96/` was not written. The v1.3.2 scan of the revision (section above) replaced this v1.1 analysis.

## Reproduce

```shell
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131   # norm_v11/, inputs_v11/, ont/ (ONT BAMs, ont_map.sbatch)
sbatch -o logs/patch9.%j.log patch_dad_chr9.sbatch $D $D/patch_v11 v11
sbatch -o logs/patchchk.%j.log patch_read_check.sbatch $D $D/patch_v11 v11
sbatch -o logs/patch9.%j.log patch_dad_chr9.sbatch $D $D/patch_v11 v11 $D/patch_v11/check/wrong_positions.patched.chr9q_h2_end.v11.tsv   # fill N
sbatch -o logs/patchchk.%j.log patch_read_check.sbatch $D $D/patch_v11 v11
# Fig. 5 steps 4-7 (scripts/pedigree/fig5_stageA), PAN027pat only, on the patched target
CID=PAN027pat_vs_PAN011_joint; IN=$D/patch_v11/inputs_v11_patched; O=$D/patch_v11/out_P_v11
A=$(sbatch --parsable -p tux -w tux05 -c 48 --mem=200G -o logs/P.aln.%j.log ../fig5_stageA/fig5_align.sbatch $CID $IN $O)
sbatch -p tux -w tux05 -c 48 --mem=480G -d afterok:$A -o logs/P.sim.%j.log ../fig5_stageA/fig5_similarity.sbatch $CID $IN $O/raw_paf/$CID.frequency32.paf.gz $O
# FastGA chain end of PAN027 paternal chr5 at one -f, one job per value
sbatch -o logs/fgf.%j.log fastga_chr5_f.sbatch $D $D/check/fastga_chr5_f v11 48
# Fig. 5 steps 4-7 at one -f (copy fig5_align_f.sbatch and ../fig5_stageA/fig5_similarity.sbatch to $D/scripts_tmp first)
bash fig5_f_submit.sh 48
```

The patched target differs from `inputs_v11/PAN027pat_vs_PAN011_joint.target.fa` only in `PAN011#joint#h2_chr9` (same contig order, other lengths checked). The query is the same file.

## Scripts

| file | what it does |
|---|---|
| `ont_map.sbatch`, `ont_submit.sh`, `sra_verify.sbatch`, `bam_check.sbatch` | download one ONT run from SRA, map it with minimap2 to a diploid (own or cross), check the BAM |
| `assembly_error_scan.sbatch` | read-vs-assembly wrong positions and depth at the chr9q ends; assembly-vs-assembly differences |
| `igv_slices.sbatch`, `screenshot.py` | BAM slices and IGV-style views of the 9q/3q tract (`screenshots/9q3q_*.png`) |
| `synteny_chr1_chr9.sbatch`, `synteny_svbyeye.R` | PAN011 chr9 h2 vs chr1 h1 synteny with SVbyEye (`screenshots/synteny_*.png`) |
| `patch_dad_chr9.sbatch`, `patch_read_check.sbatch` | patched PAN011 chr9q end and the read check |
| `fig5_patch_compare.sh` | Fig. 5 class winners on PAN027 paternal chr9q end, Run B (original v1.1) against the patched run |
| `diag_sites.sbatch`, `parent_sites.sbatch`, `read_calls.py`, `ont_site_check.sh`, `read_origin.sbatch`, `read_panel.sbatch`, `cross_igv.sh` | diagnostic sites (own copy vs donor copy) and per-read calls at those sites |
| `where_else.sbatch`, `tip_check.sbatch`, `synteny_extract.sbatch` | where a region occurs in a diploid; chromosome-end comparisons |
| `call_regions.py`, `run_sensitivity.py` | Fig. 5 call regions and run-calling sensitivity, v1.1 vs v1.3.1 |
| `flagger_v11/` | flagger (HiFi, ONT) and nucflag BEDs of the v1.1 release, for the four samples |
| `sites/` | diagnostic-site tables |
| `fastga_chr5_stop.sbatch`, `fastga_chr5_f.sbatch`, `fastga_chr5_f.summary.tsv` | FastGA alone on PAN027 paternal chr5 at one or several `-f` |
| `fig5_align_f.sbatch`, `fig5_f_submit.sh` | Fig. 5 steps 4-7 at a chosen `-f`, with a contig coverage check |
