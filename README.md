# Concerted evolution of human subtelomeres

Code, figure inputs and manuscript source for the analysis of inter-chromosomal sequence sharing at human
chromosome ends across the 465 near-complete assemblies of the Human Pangenome Reference Consortium
release 2 (232 individuals plus CHM13), with three-dimensional contact maps and a three-generation pedigree.

This is a research repository, not a software package. Most analyses read large intermediate files
(all-against-all alignments, similarity matrices, contact maps) from the cluster path
`/moosefs/guarracino/HPRCv2/PHR_III/`; the tables needed to redraw the figures are in `data/`.

## Layout

| path | content |
| --- | --- |
| `submission/` | the manuscript: `paper.tex` (single file), `bibliography.bib`, `fig/` (main and Extended Data figures), `compile.sh` |
| `paper_prep/figures/<figure>/` | one directory per figure: the script that draws it, `sources.tsv` (inputs), `caption.md` and the rendered PDF/PNG |
| `data/` | figure and analysis inputs: PHR calls per flank, CHM13 PHR intervals (`data/chm13.phrs.final.bed`), similarity matrix, community assignments, per-pair similarity and contact tables, CHM13 gene annotation |
| `scripts/phr-detection/` | contig classification and the PHR caller (`find-multichr-regions-incremental.py`) |
| `scripts/phr_flank5mb/` | PHR calls on 5 Mb flanks (extraction and all-vs-one alignment jobs) |
| `scripts/cladistics/` | duplicon copy trees (`duplicon_monophyly.py`, `plot_duplicon_trees.py`), pangenome gene families, enrichment controls |
| `scripts/conversion/` | gene-conversion tests: GENECONV wrapper, the cohort scans in 2 kb bins (`conversion_scan.py`) and at site level (`conversion_sites.py`), read and trio checks, known-answer tests (`test_*.py`) |
| `scripts/ci/` | divergence and confidence-interval analyses (paralogous versus allelic divergence, Fig. 4 inputs) and the audit of numbers quoted in the response |
| `scripts/hic/`, `scripts/human/`, `scripts/mouse/` | sequence-versus-contact analyses for Hi-C, Pore-C, CiFi and mouse meiotic Hi-C |
| `scripts/popgen/` | population differentiation (Hudson F<sub>ST</sub>) |
| `scripts/pedigree/` | the WashU pedigree analyses |
| `response/` | `RESPONSE_LETTER.md` is the point-by-point response to the referees (the only current letter), `PEER_REVIEW.md` holds the letter of the editor and the referee reports, and the rest is working material behind the answers |
| `end-to-end-report/` | a 14-section report of the whole analysis (`end-to-end-report/README.md` is the table of contents) |
| `slides/` | conference decks |

## Requirements

There is nothing to install: every script runs from a copy of this repository.
`git clone --depth 1` (1.6 GB) is enough for the figures and the tests, and the number check below needs the complete history.
We ran the commands of the next section in a new copy on 2026-12-27, on one computer with Ubuntu 25.04 and without special hardware, with these versions:

| for | programs |
| --- | --- |
| manuscript | TeX Live 2025 (`pdflatex`, `bibtex`) |
| R figures | R 4.4.3 with ggplot2 4.0.3, scales 1.4.0, ggnewscale 0.5.2, patchwork 1.3.2, data.table 1.17.2, dplyr 1.1.4, readr 2.1.5, tidyr 1.3.1, viridisLite 0.4.2 |
| Python figures, tables and tests | Python 3.12.12 with numpy 2.4.1, scipy 1.17.0, pandas 3.0.0, matplotlib 3.10.8, openpyxl 3.1.5 |
| Extended Data Fig. 7c | Inkscape 1.2.2 |
| the C++ program of step 9 | g++ 14.2.0 |

The steps under "Order of the analyses" need a cluster and programs whose versions are in Methods of the paper (`submission/paper.tex`) and in the job scripts.

## Running

Build the manuscript (needs `pdflatex` and `bibtex` only):

```
cd submission
bash compile.sh
```

Redraw a figure from its directory, for example Fig. 4 (Python, matplotlib). It reads its inputs from
`/moosefs` (`final33_reruns/final/divergence/hprc_het.json`, `final33_reruns/dup_scipy/final/duplicon_monophyly_pangenome.json`) and from `data/audit_sources/terra/telomere_profile_arm_pairs.pairs.tsv.xz` in this repository (panel c), or takes the `/moosefs` files from a local directory named by `FIG5_INPUT_DIR` that holds these two files and `data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv` under the same names. From these inputs it reproduces the figure and `Source_Data_Fig4.xlsx` of the paper:

```
cd paper_prep/figures/fig5_concerted
FIG5_INPUT_DIR=/path/to/inputs python3 figure_fig5_concerted.py
```

The R figure scripts run under guix; the manifest path is in each script's header comment.
The known-answer tests of the conversion scans need no cluster data:

```
python3 scripts/conversion/test_conversion_scan.py
python3 scripts/conversion/test_conversion_sites.py
```

Expected output: 10 and 9 lines that start with `PASS`, after 28 seconds and 1 second. A failed test stops with an error.

The commands of `submission/scripts/figures/README.md` redraw Figs. 1 to 4 and Extended Data Figs. 3 to 8 from this repository alone, each in less than 30 seconds.
In our test the redrawn figures equalled those of this repository at 100 dpi, except for labels of Fig. 2b that moved by at most 0.25 pt and for the font of Fig. 3, which its script does not embed.
Extended Data Fig. 1 consists of images of the UCSC Genome Browser, and Extended Data Fig. 2 needs tables of the cluster.

The number check recomputes the numbers of the paper and of the response to the referees from the tables in `data/`. It needs the workbook of Fig. 2, which the first command writes in about one minute:

```
python3 submission/scripts/source_data/make_source_data_fig2.py
python3 scripts/ci/audit_response_numbers.py --uncovered --lint
```

It takes about one minute and ends with exit code 0. The line with `done:` gives the number of checks and of missing numbers (0).

## Order of the analyses

This section lists the steps of the paper in the order we ran them for the final set (18,794 flanks, 15,641 PHRs, call `w500final33.f773342`, 754-seed arm partition).
Each step gives the script in this repository, the command as we ran it (copied from the job script, the Slurm submit line or the job log), its main input and its main output.
Most steps ran on the octopus cluster and read or write under `/moosefs/guarracino/HPRCv2/PHR_III`, written `$P` in the commands below (the scripts set `P=/moosefs/guarracino/HPRCv2/PHR_III` themselves).
The scripts keep the absolute cluster paths and the guix store paths of the tools they ran with, so a reader outside the cluster has to change those paths before running them.

The directory `scripts/community/` holds byte-identical copies (same md5) of cluster scripts that produced final results and had no copy in this repository, or whose repository copy was edited after the run. The job scripts `comm_final33.sbatch`, `submit_allF001.sh` and `submit_final33.sh` that ran are the copies in `scripts/phr_flank5mb/final33/` (same md5 as on the cluster):

| file in `scripts/community/` | cluster path | md5 | how we know this version ran |
| --- | --- | --- | --- |
| `detect_communities.R` | `/moosefs/guarracino/HPRCv2/scripts/community/detect_communities.R` | `bb9320ecbc5bc2ad126ef64d15784778` | md5 printed in the community job log `$P/pggb_final33/logs/comm.2927019.log` |
| `find-multichr-regions-incremental.py` | `$P/flank5mb/check/find-multichr-regions-incremental.py` | `3593465d73de71abd2e8ac12e84e3c2d` | md5 printed in the caller log `$P/flank5mb/check/logs/phr500final33.2927016.log` (the copy in `scripts/phr-detection/` is a later version with repeat masking) |
| `flank5mb_phr_call.sbatch` | `$P/flank5mb/check/flank5mb_phr_call.sbatch` | `497ab78d317fbacbb7d0eb70db691141` | file dated 2026-12-01, before job 2927016 was submitted on 2026-12-03 (the copy in `scripts/phr_flank5mb/` was edited later) |
| `flank5mb_wfmash_split.sbatch` | `$P/flank5mb/flank5mb_wfmash_split.sbatch` | `507cb2ea9d9d46168471e446da78ed35` | file dated 2026-12-01 22:17 UTC, before arrays 2925217 (2026-12-01 22:19 UTC) and 2926910 (2026-12-03 02:32 UTC) were submitted (the copy in `scripts/phr_flank5mb/` was edited later) |
| `analyze_hic_communities.py`, `sequence_hic_correlation.py` | `/moosefs/guarracino/HPRCv2/scripts/community/` | `a65ca4ef05e85e6c14e7cd860c2d40e2`, `88bada2a798298e43d996ece5cd3a1ea` | md5 printed in the contact job logs `$P/pggb_final33/logs/graphstats.2953894.log` and `flankstats.2953895.log` |
| `pggb_similarity.anynode.sbatch` | `$P/matched_sd/pggb_similarity.anynode.sbatch` | `49f53c679160a718a46c227dcca46674` | file dated 2026-11-26, before job 2973463 was submitted on 2026-12-08 |
| `all-vs-all.map.sh`, `all-vs-all.aln.sh` | `/moosefs/guarracino/HPRCv2/scripts/` | `26d2ac22729ad938ff42a34cb1faceec`, `251b025c7dbb742f76513c021830ac11` | files dated 2025-04-13 and 2025-04-16, and no job log records their md5 |

The other cluster scripts of the community pipeline (`graph_communities.sbatch`, `arm_leiden_seeds.R`, `upgma_arms.R`, `compare_partitions.py`, `extract_phr_fasta.sbatch`, `pggb_similarity.sbatch`) are already in `scripts/community_rerun/` with the same md5 as the versions that ran.

### 1. Whole-genome implicit pangenome survey (Fig. 1A)

- What it does: aligns 25,272 sampled ordered pairs of the 466 assemblies with wfmash, queries the indexed alignments in 100 kb CHM13 windows, and tests whether sharing concentrates at chromosome ends.
- Scripts: `scripts/community/all-vs-all.map.sh`, `scripts/community/all-vs-all.aln.sh`, `scripts/phr_flank5mb/fig1a/fig1a_table_tl.sbatch`, `scripts/phr_flank5mb/fig1a/process_paf.sh`, `submission/scripts/figures/make_fig1a_genomewide.R`, `scripts/ci/end_concentration_sd_null.py`, `scripts/ci/end_profile_crosscorr.py`.
- Commands (the mapping array ran in batches, the last batch was `--array=23001-25272`, and `95 inf` are the wfmash `-p` and `-P` values):

```
sbatch -p allnodes -x octopus03,octopus05,octopus11 --array=23001-25272 $dir_base/scripts/all-vs-all.map.sh $dir_base/map-ba8599f934840b4b1a836e83fee938d9c0bc5e77/random_pairs.chm13-grch38-first.txt $dir_base/map-ba8599f934840b4b1a836e83fee938d9c0bc5e77 $dir_base/map-ba8599f934840b4b1a836e83fee938d9c0bc5e77/sequences.txt $dir_base/map-ba8599f934840b4b1a836e83fee938d9c0bc5e77/sequences.txt $WFMASH 95 inf
sbatch -p allnodes -x octopus03,octopus05,octopus11 --array=1-25272 $dir_base/scripts/all-vs-all.aln.sh $dir_base/map-ba8599f934840b4b1a836e83fee938d9c0bc5e77/random_pairs.chm13-grch38-first.txt $dir_base/aln-ba8599f934840b4b1a836e83fee938d9c0bc5e77 $dir_base/map-ba8599f934840b4b1a836e83fee938d9c0bc5e77/sequences.txt $dir_base/map-ba8599f934840b4b1a836e83fee938d9c0bc5e77/sequences.txt $dir_base/map-ba8599f934840b4b1a836e83fee938d9c0bc5e77 $WFMASH 95 inf
sbatch --parsable -J fig1atl10c -o logs/%x.%j.log fig1a/fig1a_table_tl.sbatch 10000
Rscript submission/scripts/figures/make_fig1a_genomewide.R
python3 scripts/ci/end_concentration_sd_null.py --sd /moosefs/guarracino/HPRCv2/PHR_III/annotations/chm13_sd/chm13v2.0_SD.bed --perm 10000 > scripts/ci/end_concentration_sd_null.txt
python3 scripts/ci/end_profile_crosscorr.py > scripts/ci/end_profile_crosscorr.txt
```

- Input: the 466 assemblies and `octopus01:/moosefs/guarracino/HPRCv2/map-ba8599f934840b4b1a836e83fee938d9c0bc5e77/random_pairs.chm13-grch38-first.txt` (the sampled pairs, not in the repo; its first 25,272 lines are in `data/audit_sources/survey/survey_pairs_first25272.txt.xz`).
- Output: `data/hprc25272-wf.CHM13.100kb-xm5-id098-l10000-o3000.tsv.gz` and its `-qend` table, `submission/fig/MainFigures/Fig1*`.
- Note: the log of the window query (`$P/flank5mb/check/logs/fig1atl10c.2972807.log`) shows impg 0.3.4 (commit 8514a0f), not 0.4.1.

### 2. Flank extraction and the 33 excluded ends

- What it does: classifies contigs of at least 1 Mb by the arm they span, extracts the 500 kb next to each trimmed telomere (18,827 flanks) and checks every assembly join next to the telomere with the reads.
- Scripts: `scripts/phr-detection/classify_contigs.py` (commands in `scripts/phr-detection/PIPELINE.md`, stages 1 and 2), `scripts/phr-detection/scan_flank_joins.py`, `scripts/phr-detection/classify_flank_joins.py`, `scripts/phr-detection/flank_joins_coords.py`, `scripts/phr-detection/extend_n_runs.py`, `scripts/phr-detection/join_read_check.py`, `scripts/phr-detection/join_verdicts.py`, `scripts/phr-detection/kmer_arm/kmer_tel_dup.py`, `scripts/phr-detection/teldup_confirm.py`.
- Commands: as listed in `scripts/phr-detection/PIPELINE.md` for classification and extraction. The verdict table is `scripts/phr-detection/flank_joins_read_check.tsv`. `scripts/phr_flank5mb/final33/submit_final33.sh` writes the final lists:

```
grep -vxFf $W/remove5.txt $C/keep18799.txt > $W/keep18794.txt; cat $C/remove28.txt $W/remove5.txt > $W/remove33.txt
```

- Input: `$P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz` (18,827 flanks).
- Output: `$P/pggb_final33/keep18794.txt` and `$P/pggb_final33/remove33.txt`.
- Retained flanks outside an internal telomeric array (11): `scripts/phr-detection/internal_telomeres.py` on all assemblies (`internal_telomeres.sbatch`), reads at the joins with `scripts/phr-detection/join_read_check.py`, communities without them with `scripts/community_rerun/graph_communities_without.sbatch`. Tables: `data/audit_sources/phr_checks/internal_telomeres.tsv`, `internal_telomeres.reads.tsv`, `calls.no11.tsv.xz` and `pggbcomm.no11.*`.

### 3. All-against-all alignment of the 500 kb flanks

- What it does: aligns every flank against every other flank with wfmash `-p 95 -F 0.01`, one array task per target flank.
- Scripts: `scripts/community/flank5mb_wfmash_split.sbatch`, `scripts/phr_flank5mb/final33/submit_allF001.sh`, `scripts/phr_flank5mb/final33/submit_pilot40.sh`, `scripts/phr_flank5mb/final33/submit_cand15.sh`.
- Commands (419 X and Y p-arm targets first, then 40 pilot and 15 candidate targets, then the remaining 18,353 by `scripts/phr_flank5mb/final33/submit_allF001.sh`, which links all 18,827 PAFs into `$P/flank5mb/xpF/pafset_allF001`):

```
sbatch -J xpF -c 16 -p allnodes -t 01:00:00 --array=1-419%20 ../flank5mb_wfmash_split.sbatch --flanks <500 kb FA> --targets xpF/targets_xyp.txt --parts 4 --parallel 4 --out-dir xpF/paf_F001 --extra "-F 0.01"
sbatch -J cand15F -c 16 -p allnodes -t 01:00:00 --exclude=octopus05,octopus06,octopus07 --array=1-$(wc -l < targets_cand15.txt) ../flank5mb_wfmash_split.sbatch --flanks $F --targets targets_cand15.txt --parts 4 --parallel 4 --out-dir cand15_F001 --extra "-F 0.01"
sbatch --parsable -J allF -c 16 -p allnodes -t 02:00:00 --exclude=octopus05,octopus06,octopus07 --array=1-$(wc -l < targets_rest.txt)%20 ../flank5mb_wfmash_split.sbatch --flanks $F --targets targets_rest.txt --parts 4 --parallel 4 --out-dir paf_F001 --extra "-F 0.01"
```

- Input: `$P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz`.
- Output: `$P/flank5mb/xpF/pafset_allF001/` (18,827 PAFs, job 2926910 for the last array).

### 4. PHR calling

- What it does: indexes the PAFs of the 18,794 kept flanks with IMPG 0.4.1 and scans each flank from the telomere in 5 kb windows, keeping windows with at least five alignments from each of at least two chromosomes at 95% identity.
- Scripts: `scripts/community/flank5mb_phr_call.sbatch`, `scripts/community/find-multichr-regions-incremental.py`, submitted by `scripts/phr_flank5mb/final33/submit_final33.sh` (job 2927016).
- Command:

```
sbatch --parsable --dependency=afterok:2926910 -p tux --mem=600G -J phr500final33 -o $C/logs/phr500final33.%j.log $C/flank5mb_phr_call.sbatch \
  --paf-dir $P/flank5mb/xpF/pafset_allF001 --prefix hprcv2.1Mb.telo_500kb_trimmed.all-vs- --keep $W/keep18794.txt --sequences $W/keep18794.txt \
  --fai $P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz.fai --max 500000 --impg /gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg \
  --caller $C/find-multichr-regions-incremental.py --out $C/out/w500final33.f773342
```

- Inside it, the caller runs with `--window 5000 --step 5000 --max 500000 --min-identity 0.95 --min-output-length 3000 --min-diff-chrs 2 --min-count 5 --min-consecutive-stop 4`.
- Input: `$P/flank5mb/xpF/pafset_allF001/`, `$P/pggb_final33/keep18794.txt`.
- Output: `$P/flank5mb/check/out/w500final33.f773342.calls.tsv` (15,641 PHRs) and `.per_window.tsv`.
- PHR call on 5 Mb flanks (lengths of the acrocentric and Xp/Yp PHRs): `scripts/final33_reruns/full5mb/submit.sh` (runs `shard.sbatch`, `chunk.sbatch`, `merge.sh`).
- Sensitivity calls (identity, alignment count, repeat masks): `scripts/phr_flank5mb/final33/submit_variants.sh`, `scripts/phr_flank5mb/final33/submit_mask_skip.sh`. Summary numbers: `scripts/phr-detection/phr_call_summary.py`. Alignment-free check: `scripts/phr_flank5mb/kmer_final33/submit.sh` and `scripts/final33_reruns/mash_screen_chm13.sbatch` with `scripts/final33_reruns/mash_screen_summary.py`. TE content of the PHRs lost under repeat masking: `scripts/phr-detection/masked_lost_te_content.py` (output `scripts/phr-detection/masked_lost_te_content.final.txt`). Mash distances between the CHM13 arms and the ten closest arm pairs: `scripts/final33_reruns/mash_chm13_arms.sbatch` (job 2994603, output `scripts/final33_reruns/mash_chm13_arms.partition_impact.txt`).

### 5. PHR FASTA, pggb graph and odgi similarity

- What it does: extracts the 15,641 PHR sequences, builds the pggb graph at 95% identity and computes the all-pairs Jaccard similarity with odgi.
- Scripts: `scripts/community_rerun/extract_phr_fasta.sbatch` (job 2927017), `scripts/community_rerun/pggb_similarity.sbatch` (job 2927018, which runs `pggb -i $FA -o $O -p 95 -D $T -t 48` and `odgi similarity -i $G -t 48 -P --all`), both submitted by `scripts/phr_flank5mb/final33/submit_final33.sh`.
- Commands:

```
sbatch --parsable --dependency=afterok:$A -J phrfa33 -o $W/logs/phrfa.%j.log $P/pggb_clean28/extract_phr_fasta.sbatch \
  --calls $C/out/w500final33.f773342.calls.tsv --flanks $P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz --out $W/hprcv2.1Mb.telo_trimmed.p95.id95.final33.fa
sbatch --parsable --dependency=afterok:$B -w tux05 -p tux -c 96 --mem=700G -J pggbfinal33 -D /scratch/guarracino -o $W/logs/pggb.%j.log $P/pggb_clean28/pggb_similarity.sbatch \
  --fasta $W/hprcv2.1Mb.telo_trimmed.p95.id95.final33.fa.gz --out /scratch/guarracino/pggb_final33/pggb --stage /scratch/guarracino/pggb_final33
```

- We moved job 2927018 to octopus02 with 48 CPUs before it started (`scontrol update`), so it ran there.
- Input: `$P/flank5mb/check/out/w500final33.f773342.calls.tsv`.
- Output: `$P/pggb_final33/hprcv2.1Mb.telo_trimmed.p95.id95.final33.fa.gz`, `$P/pggb_final33/pggb/hprcv2.1Mb.telo_trimmed.p95.id95.final33.fa.gz.6e0e250.11fba48.645f51d.smooth.final.similarity.tsv.gz`.
- PHRs in the main graph component (15,191 of 15,641): `scripts/final33_reruns/odgi_maincomp.sbatch`.

### 6. Arm-level and sequence-level communities and the 1,000-seed scan

- What it does: builds the arm distance matrix (mean Jaccard distance), runs arm-level Leiden and UPGMA, sequence-level Leiden, then repeats arm-level Leiden with 1,000 seeds.
- Scripts: `scripts/phr_flank5mb/final33/comm_final33.sbatch`, which runs `scripts/community_rerun/graph_communities.sbatch`, which runs `scripts/community/detect_communities.R`, `scripts/community_rerun/upgma_arms.R`, `scripts/community_rerun/arm_leiden_seeds.R` and `scripts/community_rerun/compare_partitions.py` (job 2927019).
- Command:

```
sbatch --parsable --dependency=afterok:$D -w tux05 -p tux -c 48 --mem=700G -t 2-00:00:00 -J commfinal33 -o $W/logs/comm.%j.log $W/comm_final33.sbatch \
  /scratch/guarracino/pggb_final33/pggb $W/hprcv2.1Mb.telo_trimmed.p95.id95.final33.fa.gz.fai $W/comm_scripts /scratch/guarracino/pggb_final33/communities
```

- Inside it, arm-level Leiden is `Rscript detect_communities.R --similarity $T --organism human --level arm --output-prefix $O/arm` and the seed scan is `Rscript arm_leiden_seeds.R $O/arm.dist_matrix.tsv $O/arm-leiden.reference.tsv 1000 $O/arm-leiden`.
- Input: the odgi similarity table of step 5.
- Output: `$P/pggb_final33/communities/` (`arm.dist_matrix.tsv`, `arm-leiden.seeds.tsv`, `arm-upgma.communities.tsv`, `seq-k75-r0.8.seq-leiden.communities.tsv`). The 754-seed partition is `data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv` (cluster file `$P/pggb_final33/communities/arm.arm-leiden.communities.freq754.tsv`).

### 7. Arm bootstrap

- What it does: resamples PHRs within each arm 1,000 times, recomputes the arm matrix and counts how often neighbour-joining and UPGMA trees recover each community.
- Scripts: `scripts/cladistics/jaccard_boot/jaccard_boot_matrices.sbatch`, `scripts/cladistics/jaccard_boot/jaccard_boot_matrices.py`, `scripts/cladistics/jaccard_boot/jaccard_boot_trees.R` (checksums in `scripts/cladistics/jaccard_boot/MANIFEST.tsv`).
- Commands (job 2994585, then the trees locally with ape 5.8.1):

```
sbatch /moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/jaccard_boot/scripts/jaccard_boot_matrices.sbatch /moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/jaccard_boot/scripts
cd scripts/cladistics/jaccard_boot; Rscript jaccard_boot_trees.R arm_boot.tsv.gz /home/guarracino/git/phrs/data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv clade_support.tsv
```

- Input: the odgi similarity table, `$P/pggb_final33/communities/arm.dist_matrix.tsv`.
- Output: `arm_boot.tsv.gz` (1,001 matrices), `scripts/cladistics/jaccard_boot/clade_support.tsv`.
- Bootstrap over the graph: `scripts/cladistics/jaccard_boot/jaccard_block_boot.py` gives random weights to blocks of the graph (10 kb and 100 kb, 4 GPUs of lambda01), then the same trees and the Leiden clustering of every replicate. Output: `scripts/cladistics/jaccard_boot/block_{10,100}kb.clade_support.tsv` and `block_{10,100}kb.leiden.replicates.tsv.gz`.

```
python3 jaccard_block_boot.py $P/pggb_final33/pggb/*.final.gfa $P/pggb_final33/communities/arm.dist_matrix.tsv 10000 1000 4 b10000.tsv.gz
Rscript jaccard_boot_trees.R b10000.tsv.gz /home/guarracino/git/phrs/data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv block_10kb.clade_support.tsv
Rscript jaccard_boot_leiden.R b10000.tsv.gz /home/guarracino/git/phrs/data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv 3 14 block_10kb.leiden
```

### 8. Allelic and paralogous divergence, exchange regimes, telomere length

- What it does: computes allelic and paralogous divergence per arm pair and per distance bin from the 18,794 PAFs, classifies communities into exchange regimes (Extended Data Table 2) and correlates telomere length with the divergence ratio.
- Scripts: `scripts/final33_reruns/div.sbatch` (runs `scripts/ci/hprc_heterolog_divergence.py` and `scripts/ci/telomere_end_ratio_curves.py`), `scripts/community_rerun/community_tiers.py`, `scripts/ci/telomere_length_by_end.py`, `scripts/final33_reruns/final33_numbers.py`. The repository copies of `scripts/final33_reruns/finish.sbatch` and `scripts/final33_reruns/agg.sbatch` were edited after the final runs (partition file name).
- Commands (from `$R = /moosefs/guarracino/HPRCv2/PHR_III/final33_reruns`, job 2985171, then the tier and telomere steps inside `finish.sbatch`, job 2985195, which Slurm marks FAILED because its last step, a comparison with the regression run, found differences after the outputs below were written):

```
sbatch --parsable -D /moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/logs -o /moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/logs/div.final.%j.log scripts/div.sbatch final /moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/final/divergence
python3 $R/scripts/community_tiers.py $R/final/divergence/hprc_het.json $R/data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.freq754.tsv $R/data/ED_community_tier_table.tsv tiers.final.tsv
python3 $R/scripts/telomere_length_by_end.py --telo-dir /moosefs/pangenomes/HPRCv2/telomeres --fai $R/lists/final.fai --het $R/final/divergence/hprc_het.json --communities $R/data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.freq754.tsv --out $R/final/telo.part/telomere_length_by_end.tsv
```

- Input: the 18,794 PAFs of step 3.
- Output: `$R/final/divergence/hprc_het.json`, `$R/final/divergence/telomere_end_curves.json`, `$R/report/tiers.final.tsv`, `$R/final/telo/telomere_length_by_end.tsv`.
- Interval of the telomere-length correlation, with whole communities resampled: `python3 scripts/ci/telomere_length_community_bootstrap.py scripts/ci/telomere_length_by_end.tsv hprc_het.json > scripts/ci/telomere_length_community_bootstrap.txt` (`hprc_het.json` is `data/audit_sources/homogenization/hprc_het.json.xz` decompressed).
- Promoter of telomeric repeat-containing RNA at chromosome tips: `scripts/ci/terra_tip.sbatch` (runs `scripts/ci/terra_tip_composition.py`, summary `scripts/ci/terra_tip_summary.py`, outputs `scripts/ci/terra_tip_summary.tsv` and `scripts/ci/terra_tip_tss.tsv`) and `scripts/ci/terra_alignability.py`.

### 9. Duplicon copy trees and gene conversion

- What it does: finds copies of 30 duplicon families with FastGA, builds neighbour-joining trees and tests whether each arm forms its own clade, runs GENECONV on five families, and scans all windows in 2 kb bins and at site level for converted tracts.
- Scripts: `scripts/final33_reruns/dup.sbatch` (runs `scripts/cladistics/duplicon_monophyly.py`), `scripts/final33_reruns/gcall_lambda.sh` (runs `scripts/conversion/geneconv_families.py` and `scripts/conversion/geneconv_summary.py`), `scripts/final33_reruns/conv.sbatch` (runs `scripts/conversion/conversion_scan.py` and `scripts/conversion/conversion_sites.py`, we use the site-level output), `scripts/final33_reruns/conv_exact.sbatch` (runs `scripts/conversion/conversion_scan.py` with the exact comparison at the 0.25% threshold), `scripts/conversion/sim_scan_array.sbatch` (the same scan on simulated ends), `scripts/final33_reruns/agg.sbatch` (runs `scripts/conversion/conversion_aggregate.py`, `scripts/conversion/conversion_flagger_overlap.py`, `scripts/conversion/conversion_sites_aggregate.py`, `scripts/conversion/sites_cluster_null.py`, `scripts/conversion/sites_flagger_events.py`), `scripts/final33_reruns/realign_final.sh`, `scripts/conversion/tract_read_support.sh`.
- Commands (from `$R`, jobs 2991935, 2985172, 2996073 to 2996077, 2996145 and 3004124, GENECONV on lambda01):

```
sbatch --parsable --exclude=octopus07 -o /moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/logs/dup.final.%j.log scripts/dup.sbatch final /moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/dup_scipy/final
nice -n 10 bash gcall_lambda.sh final $R/gcall/final
sbatch --parsable -D /moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/logs --array=1-200%25 -o /moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/logs/conv.final.%A_%a.log scripts/conv.sbatch final /moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/final/conversion
sbatch --parsable --array=1-200 -o $R/conv_threshold_check/logs/%a.%A.log conv_threshold_check/rescan.sbatch  # scripts/final33_reruns/conv_exact.sbatch in this repository
sbatch --parsable --array=1-25%8 -o /moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/certain/review/no11/logs/simarms.%a.%A.log simarms.sbatch  # scripts/conversion/sim_scan_array.sbatch in this repository
sbatch --parsable -o $R/conv_threshold_check/logs/agg.%j.log scripts/agg.sbatch $R/conv_threshold_check /moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.freq754.tsv
```

- One founding copy per arm against repeated exchange: `scripts/conversion/two_way_scan.sbatch` (array of 200) and `scripts/conversion/unique_bins.sbatch` (array of 100) on the cluster, `scripts/conversion/sum_tables.py` sums their tables, and `scripts/conversion/one_founder_tests.py` runs the simulations of `scripts/conversion/one_founder_null.cpp` (about 5 minutes on 16 cores). `scripts/conversion/copy_tree_transfers.py` counts the transfers in the copy trees.
- Other checks of the scan: `scripts/conversion/conversion_donor_arms.sbatch` (all arms that pass the threshold), `scripts/conversion/plant_final.sbatch` and `scripts/conversion/plant_exact.sbatch` (planted segments, scored by `scripts/conversion/plant_eval.py`).
- The tables of both are in `data/audit_sources/homogenization/`, with their origin in `MANIFEST.tsv`.

```
sbatch --parsable --array=1-200 $R/conv_threshold_check/two_way_scan.sbatch
sbatch --parsable --array=1-100 $R/conv_threshold_check/unique_bins.sbatch
sbatch --parsable --array=1-200 $R/conv_threshold_check/conversion_donor_arms.sbatch
g++ -O3 -o one_founder_null scripts/conversion/one_founder_null.cpp
D=data/audit_sources/homogenization; python3 scripts/conversion/one_founder_tests.py $D/two_way_scan.tsv.xz data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv ./one_founder_null one_founder_
```

- Input: the window FASTA and PAFs of steps 2 and 3, `$P/pggb_final33/remove33.txt`.
- Output: `$R/dup_scipy/final/duplicon_monophyly_pangenome.json`, `$R/gcall/final/summary.txt`, `$R/conv_threshold_check/agg/` (its `sites` is a link to `$R/final/conversion/sites`).
- Sister-clade control on flank copies (124 family-arm combinations): `scripts/cladistics/flank_sister_control.sbatch` (runs `flank_sister_control.py`, output `scripts/cladistics/flank_sister_control.final.tsv`).

### 10. Gene-ontology enrichment and the matched-duplication control

- What it does: tests every GO and Reactome term for an excess of physical gene copies inside CHM13 PHRs, and repeats the test on 155 matched segmental-duplication loci.
- Scripts: `scripts/ci/ontology_final_phr.sbatch`, `scripts/ci/ontology_final_phr.py`, `scripts/ci/m9_matched_sd_enrichment.py`.
- Before the test, two records of one gene on the same DNA count once: `scripts/ci/one_copy_per_locus.py`.
- Command (job 2997034):

```
sbatch --parsable -D $P/matched_sd/ontology_final -o $P/matched_sd/ontology_final/logs/ontofin.%j.log $P/matched_sd/ontology_final/in_one_copy/ontology_final_phr.sbatch $P/matched_sd/ontology_final/in_one_copy $P/matched_sd/ontology_final chm13_msd_cen_c0.25.pairs.tsv
```

- Input: `data/chm13.phrs.final.bed`, `paper_prep/_brainstorming/matched_sd_control/final33/chm13_msd_cen_c0.25.pairs.tsv`.
- Output: `$P/matched_sd/ontology_final/out.2997034/`, compact copies in `paper_prep/_brainstorming/chm13_copy_enrichment/ontology_final/`.
- Enrichment with each gene family counted once (none of the 189 terms): `scripts/ci/m9_family_collapsed.sbatch` (runs `m9_family_collapsed.py`, log `scripts/ci/m9_family_collapsed.log`).
- Copies in PHRs against copies in the matched duplications, term by term (154 of the 189 terms): `python3 scripts/ci/m9_phr_vs_control_direct.py scripts/ci/m9_phr_vs_control_direct.tsv`.

### 11. Contacts between chromosome ends in Hi-C, Pore-C and CiFi

- What it does: simulates reads without any contact between chromosomes to see which correlation misplaced reads alone create, finds the contacts that no single chromosome explains, tests on the real reads whether these are ligations, and compares their density between similar and less similar arms, inside the PHRs, next to them and in matched duplications.
- Every program prints its arguments with `head -20 FILE`. Programs in `scripts/hic/`, in the order of the runs:

| step | programs | output (in `$P/simhic_final33/` unless a path is given) |
|---|---|---|
| Contact maps | `simrerun/run_simchain.sh` (HiC-Pro 3.0.0, pairtools and cooler as for the real maps), `contact_stats.sbatch` | `$P/HiC/`, `$P/pggb_final33/cascade/` |
| Simulated reads without contacts between chromosomes | `sim_hic_null.sbatch` (`sim_hic_null.py`), `sim_porec_null.sbatch` (`sim_porec_null.py`), `adjust_distances.py` (distances of the simulated Pore-C and CiFi contacts, fitted to the real maps), `sim_hic_placement.py`, `misplaced_reads_similarity.py` | `realdist/{HG002,CHM13}_{1,2}/`, `data/audit_sources/contact3d/misall/`, `logs/mis.log` |
| Correlation by mapping quality (ED3) | `mapq_sweep/twin_mapq.sbatch` (`mapq_sweep/thin_mcool.py`, `splice_twin.py`, `rebalance_stats.sbatch`) | `realdist/twin_mapq/`, `data/audit_sources/contact3d/mapq.txt` |
| Uniquely mappable bins | `unique_bins.sbatch` (`unique_bins_contacts.py`), `unique_bins_free.py`, as many bins drawn at random `unique_bins_random.sbatch` (`unique_bins_random.py`) | `uniqbins5/`, `data/audit_sources/contact3d/logs/ubin.log`, `data/audit_sources/contact3d/unique_bins_random.tsv` |
| Reads between PHRs, real and simulated true contacts | `hic_contact_reads.sbatch`, `contact_reads.sbatch`, `contact_reads_sim.sbatch` | `realdist/contact_reads/` |
| Search of both pieces on the chromosome ends and in the whole genome | `contact_read_check.sbatch`, `submit_genome_split.sh` (`contact_genome_split.sbatch`, `contact_genome_check.py`, `genome_edits.cpp`) | `realdist/genome_split/` |
| Direction of the two pieces (Fig. 3a) | `contact_direction.py classes` | `data/audit_sources/contact3d/direction/` |
| Copies of a molecule | `contact_copies.py`, check with whole reads `contact_copies_whole_reads.py` | `data/audit_sources/contact3d/logs/porec_copies.log` |
| Compartment, Alu and L1 of the arms | `armcov_partial.sbatch` (`arm_covariates.py`), for the four added genomes `genome_compartments.sbatch` (`genome_domains.py`, `compartments_by_chromosome.py`) and `fill_compartments.py` | `armcov5/` |
| Density by similarity (Fig. 3b) | `contact_certain_ratio.py table`, then `ratio`, `leave`, `known`, and `contact_permutation_check.py` | `data/audit_sources/contact3d/ratio/`, `logs/` |
| Largest share of true contacts, its assumption and the blind spot of the model | `contact_true_ceiling.sbatch` (`contact_replaced_distance.py`, `contact_true_places.py`, `contact_true_ceiling.py`, `contact_model_blind.py`) | `data/audit_sources/contact3d/ceiling/` |
| Next to the PHRs (Fig. 3c) | `neighbour_contacts.py windows`, `hic_contact_reads.sbatch` with `DOMAINS` and `OTHER_CHROMOSOMES=1`, `neighbour_contacts.sbatch` with `genome_fast.sh` (`genome_seeds.cpp`), `neighbour_contacts.py arms`, `contact_certain_ratio.py ratio` | `realdist/neighbours/`, `data/audit_sources/contact3d/nb/` |
| Epstein-Barr virus in the reads | `virus_reads.sbatch` | `data/audit_sources/contact3d/virus_reads.tsv` |
| Matched duplications | `matched_sd_select.py`, `contact_control_loci.py`, `contact_control_loci.sbatch` (sequences of the loci), `contact_control_split.sbatch`, `contact_genome_check.sbatch` (search in the whole genome), `contact_monomers.sbatch`, `contact_certain_loci.py` | `$P/matched_sd/final33/`, `data/audit_sources/contact3d/loci/` |

- Commands of the last step of Fig. 3b (tables of the four maps in `T`, then the ratio for all ends (0), without the acrocentric short arms (1) and also without X and Y (2), with 3 and with 9 extra edits and 9,999 permutations):

```
K=data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv
python3 scripts/hic/contact_certain_ratio.py table maps.tsv T
for x in 3 9; do for m in 0 1 2; do RESULT=main.tsv python3 scripts/hic/contact_certain_ratio.py ratio T $K $x $m 9999 0; done; done
python3 scripts/hic/contact_text_values.py data/audit_sources/contact3d 98.7 4.5 13.9
```

- Input: the HG002 Pore-C and CiFi reads and the Hi-C reads of CHM13, HG002, HG00658, NA19036, HG02148 and HG02559 (Data availability of the paper), their assemblies under `$P/HiC/`, the PHR call and the arm matrix of step 6.
- Output: `data/audit_sources/contact3d/` holds the final tables, and `scripts/hic/contact_text_values.py` turns them into every number of the text.

### 12. Mouse meiotic Hi-C

- What it does: calls PHRs on a haploid mouse reference (B6 chromosomes 1 to 19, X and Y from two other assemblies), maps the spermatocyte Hi-C of four meiotic stages to it and tests whether the read pairs between PHRs are ligations.
- Scripts in `scripts/mouse/b6remap/`: `build_b6xym_index.sbatch`, `phr_recall_b6xy.sbatch`, `mask.sbatch` (RepeatMasker), `submit_remap.sh` and `submit_resume.sh` (HiC-Pro in parts), `read_profiles.sbatch` (errors of the real reads, for the simulated contacts). Scripts in `scripts/hic/`: `hic_contact_reads.sbatch`, `contact_read_check.sbatch`, `contact_genome_check.sbatch`, `contact_direction.py satellite`.
- Input: the assemblies and Hi-C runs of the Data availability section. We dumped both mates of run SRR12376887 again from the validated SRA file, because the first copy of the second mate was damaged: `scripts/mouse/redump_SRR12376887_pairs.sbatch`.
- Output: `$P/mouse_T2T/b6remap/`, `data/audit_sources/contact3d/mouse/`.

### 13. Population differentiation

- What it does: scores each PHR's similarity to its own arm against the other arms of its community, tests superpopulation enrichment per block, computes Hudson F<sub>ST</sub> with a block jackknife over all 16 blocks that can be tested and in the five that the Fisher test selects, and compares it with the genome-wide F<sub>ST</sub> of the HPRC v2 variant calls.
- Scripts: `scripts/popgen/xarm231.sh` (runs `scripts/popgen/cross_arm_affinity.py`), `scripts/popgen/fst_from_affinity.py`, `scripts/popgen/fst_all_blocks.py`, `scripts/popgen/genomewide_fst_hprcv2.sbatch`, `scripts/popgen/genomewide_fst_hprcv2.py`.
- Commands (on lambda01, the core line of `scripts/popgen/xarm231.sh`, then the genome-wide baseline):

```
$PY $S $D/sim.tsv.gz $D/arm.arm-leiden.communities.freq754.tsv $D/x231.tsv HG00272,CHM13
FST_DIR=/mnt/nvme3n1/guarracino/phrs_fst SLURM_JOB_ID=lambda01b SLURM_CPUS_PER_TASK=10 SCRIPT_DIR=/moosefs/guarracino/HPRCv2/PHR_III/popgen_final33/bin bash genomewide_fst_hprcv2.sbatch /moosefs/guarracino/HPRCv2/PHR_III/popgen_final33/bin/hprcv2.sample_superpopulation.tsv /moosefs/guarracino/HPRCv2/PHR_III/popgen_final33/fst/freq754.matched.tsv /moosefs/guarracino/HPRCv2/PHR_III/popgen_final33/fst/genomewide_hprcv2.tsv /moosefs/guarracino/HPRCv2/PHR_III/popgen_final33/fst/freq754.matched_hprcv2.tsv
python3 scripts/popgen/fst_from_affinity.py $P/popgen_final33/affinity.final.freq754_231x.lambda01.tsv data/hprcv2.sample_superpopulation.tsv data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv 20261208 $P/popgen_final33/fst_hudson_ratio/freq754_231x
python3 scripts/popgen/genomewide_fst_hprcv2.py combine $P/popgen_final33/fst_hudson_ratio/genomewide_hprcv2.tsv $P/popgen_final33/fst_hudson_ratio/freq754_231x.matched.tsv $P/popgen_final33/fst_hudson_ratio/freq754_231x.matched_hprcv2.tsv $P/popgen_final33/fst/genomewide_run_lambda01/run.lambda01b/blocks.chr*.tsv
python3 scripts/popgen/fst_all_blocks.py data/audit_sources/community/affinity.final.freq754_231x.lambda01.tsv.xz data/hprcv2.sample_superpopulation.tsv scripts/popgen/fst_final/genomewide_hprcv2.tsv scripts/popgen/fst_final/freq754_231x.fisher.tsv data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv scripts/popgen/fst_all_blocks/freq754_231x
```

- Input: the odgi similarity table, the 754-seed partition, `data/hprcv2.sample_superpopulation.tsv`, `hprc-v2.0-mc-chm13.wave.vcf.gz`.
- Output: `$P/popgen_final33/affinity.final.freq754_231x.lambda01.tsv`, `$P/popgen_final33/fst_hudson_ratio/freq754_231x.*`, `$P/popgen_final33/fst_hudson_ratio/genomewide_hprcv2.tsv` (subtelomeric F<sub>ST</sub> by the Hudson estimator of Bhatia et al. 2013 and the ratio of sums over the five blocks, as the genome-wide one. `$P/popgen_final33/fst/` holds the earlier run without the sample-size correction and with the mean of the block values, `$P/popgen_final33/fst_hudson/` the Hudson estimator with the mean of the block values).
- `scripts/popgen/fst_all_blocks/` holds the F<sub>ST</sub> over all blocks that can be tested, which the paper quotes, at five label thresholds and three minimum numbers of sequences, and over the five blocks of the Fisher test and the other 11 (`freq754_231x.runs.tsv`), and the values per block (`freq754_231x.blocks.tsv`).
- `scripts/popgen/fst_final/` holds copies (same md5) of four final tables (`freq754_231x.matched_hprcv2.tsv`, `freq754_231x.blocks.tsv`, `freq754_231x.fst_per_arm_per_pair.tsv`, `genomewide_hprcv2.tsv`). `freq754_231x.fisher.tsv` (block-selection Fisher tests, md5 319d90d9bbc8e3274f8fe3efc3005c2e) and its run log `freq754_231x.log` (md5 f5a053b95f5cc837559adcaec1b6c76b) come from `scripts/popgen/fst_from_affinity.py` on `data/audit_sources/community/affinity.final.freq754_231x.lambda01.tsv.xz` (origin md5 085066244dd3e4590297f627fd9f9ac7) with seed 20261208. `scripts/cladistics/arm_module_arm_permutation.final33.freq754.tsv` comes from `python3 scripts/cladistics/arm_module_arm_permutation.py scripts/cladistics/arm_module_order.final33.freq754.tsv data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv 20000000 1 PROCESSES`. `python3 scripts/ci/audit_response_numbers.py` computes each quoted value from them and from the other tables listed in its header, and checks the phrase in `submission/paper.tex` and `response/RESPONSE_LETTER.md` (exit 1 on a mismatch).
- `python3 scripts/ci/bib_from_doi.py` compares every cited entry of `submission/bibliography.bib` with doi2bib (DOI registry) and PubMed. With entry keys it rewrites their authors, volume, issue, pages and DOI from those sources.
- The audit covers every number of the paper and of the letter. One file per topic in `scripts/ci/audit_groups/` (`survey`, `phr_detection`, `phr_checks`, `community`, `enrichment`, `contact3d`, `contact_methods`, `mouse_discussion`, `homogenization`, `terra`, `pedigree`) computes the values, and the `make_*_sources.*` scripts beside them copy compact final-set tables from the cluster into `data/audit_sources/<topic>/` (20.6 MB in total, `xz -9e` for the larger ones), each folder with a `MANIFEST.tsv` (file, origin, md5 of the origin, how). `--uncovered` lists the numbers that no phrase covers, `--lint` the numbers typed by hand in a phrase, and `AUDIT_GROUPS=a,b` runs a subset.
- The tables `scripts/ci/fst_per_arm_per_pair.tsv`, `scripts/ci/fst_block_jackknife.tsv` and `scripts/popgen/matched_fst_d_m6.tsv` come from an earlier PHR set and are not the final result.

### 14. Pedigree

- What it does: corrects the WashU pedigree assemblies (release v1.3.2), aligns whole chromosomes of parent and child in 2 kb windows, finds runs that match a non-homologous chromosome, compares each run with the inherited copy, repeats the scan without a mapping filter and tests both against permuted parent-child pairs.
- Scripts: `scripts/pedigree/fig5_v131_check/run_v132.sh`, `scripts/pedigree/fig5_v131_check/make_v132_package.sh`, `scripts/pedigree/fig5_v131_check/p1/run_p1.sh` (step map in `scripts/pedigree/fig5_v131_check/p1/steps.tsv`, every submit line in `scripts/pedigree/fig5_v131_check/p1/submitted.tsv`).
- Commands (the assemblies with `run_v132.sh ROOT CORES_1 CORES_2 CORES_3 CORES_4`, then):

```
bash make_v132_package.sh 80-111
bash run_p1.sh --submit v132
```

- Input: the released WashU assemblies and the HiFi, ONT and Illumina reads of the four individuals.
- Output: `release_v1.3.2/` under the pedigree working directory and the run tables (job 2994224, `figs_cluster.sbatch`).
- Centromere mask in each assembly's own coordinates: `scripts/pedigree/fig5_v131_check/cenfix/` (`cen_mask.py`, README there).
- Scan of the paper (whole chromosomes, 10:10 filter), comparison with the inherited copy, second scan, implanted exchanges and permuted pairs: `scripts/pedigree/fig5_v131_check/wholecmp/` (README there, every submit line in `submitted.tsv`, those of the exchanges implanted for the scan of the paper in `submit_main_implants.sh`).
- Genome-wide identity-margin distribution (Methods, Response Fig. 2): `scripts/pedigree/fig5_v131_check/margins/margins.py` and `plot_margins.R`, output `scripts/pedigree/fig5_v131_check/wholecmp/margins/`.

### 15. Figures, Source Data and the manuscript

- What it does: draws every figure from the final tables, writes one Source Data workbook per figure and builds the PDF.
- Scripts: the generator of each figure is listed in `submission/scripts/figures/README.md`, the Source Data scripts are `submission/scripts/source_data/make_source_data_*.py` and `submission/scripts/make_pedigree_source_data.py`.
- Commands (examples, the full list with arguments is in `submission/scripts/figures/README.md`):

```
Rscript submission/scripts/figures/make_fig1b_lengths.R data/all-vs-all.1Mb.p95.id95.len.final33.tsv
Rscript submission/scripts/figures/make_fig2a_pggb_layout.R --layout data/fig2a_pggb_layout.final33.og.lay.tsv.gz --node-comm data/fig2a_node_community.final33.freq754.tsv.gz --anchor-nodes data/fig2a_anchor_nodes.final33.tsv --rotate 332
Rscript submission/scripts/figures/make_fig2bc_jaccard_heatmaps.R data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv paper_prep/figures/fig1/architecture_per_arm.tsv data/chm13.phrs.final.bed data/all-vs-all.1Mb.p95.id95.len.final33.tsv data/chm13.chrom.sizes
Rscript submission/scripts/figures/make_fig3_contacts.R
cd paper_prep/figures/fig5_concerted && python3 figure_fig5_concerted.py
python3 submission/scripts/source_data/make_source_data_fig1.py
cd submission && make
```

- Input: `data/`, `data/final33/` and the cluster outputs of steps 4 to 14.
- Output: `submission/fig/`, `submission/source_data/`, `submission/paper.pdf`.

## License

The code of this repository is released under the MIT License (`LICENSE`). Files from other authors keep their own license, for example the Springer Nature class `submission/jnl.cls` and the figure described in `slides/v2-review-zoom/_revision_assets/v9/leiden_figure_slide/LICENSE.md`.
