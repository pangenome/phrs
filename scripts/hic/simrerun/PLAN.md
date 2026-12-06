# Rerun of the R1-M4 simulation chain: REG (paper PHR set) and FIN (final PHR set)

Prepared 2026-12-06 (MST, UTC-7). Nothing was submitted and nothing was written on moosefs.
The only file written on the cluster is the source copy in `octopus01:/home/guarracino/simrerun_src_20261206/` (home on /export2, not moosefs), identical by md5 to `cluster_src/` here.
Run directories: REG = `/moosefs/guarracino/HPRCv2/PHR_III/simhic_reg_paper`, FIN = `/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33`. Neither exists (checked 20:33 UTC = 13:33 MST).
Below, `$X` is REG or FIN, `$Q` the original `/moosefs/guarracino/HPRCv2/PHR_III/simhic`, `$P` = `/moosefs/guarracino/HPRCv2/PHR_III`, `$HC` = `$P/HiC`.

## Files in this folder

| file | what |
|---|---|
| `PLAN.md` | this plan |
| `steps_plan.tsv` | 75 rows: every step of `commands_in_order.txt` (74 sections) plus the added `chm13_null_pk40` job, with the action (rerun, symlink, not submitted), the driver key, the REG and the FIN sbatch line, and notes |
| `cluster_src/run_simchain.sh` | the driver, one per run by its first argument (`reg` or `fin`), with `--dry-run` |
| `cluster_src/hic/` | the 40 current `scripts/hic` files the chain uses, 22 of them patched (variables instead of hard-coded simhic, analysis and job-ID paths) |
| `cluster_src/new/` | new helper scripts: `assemble_upstream.sbatch`, `rates_step.sbatch`, `numbers_files.sbatch`, `numbers_map.tsv`, `check_reg.py`, `check_reg.sbatch` |
| `cluster_src/make_numbers_root.sh` | local: repository-like root so that `similarity_contact_numbers.py` prints the numbers of one run |
| `patch/scripts_hic.patch` | the 22 script changes as one patch against repo HEAD e2112d8 (`git apply --check` passes, not applied) |
| `dryrun_{reg,fin}.stdout.txt` | dry-run output (151/152 `DRY:` lines each) |
| `dryrun_{reg,fin}.sbatch_lines.txt` | the 70 (REG) and 69 (FIN) sbatch lines with `$X`, `$HC`, `$DATA`, `$EXP` abbreviated |
| `dryrun_{reg,fin}.xtrace.txt` | the `set -x` trace of the dry runs |
| `upstream_check/` | local rebuild of the PHR and flank BEDs, domains and regions for both PHR sets, and the pair-correlation check (tools in `upstream_check/tools/`) |
| `cluster_copies/` | read-only copies of cluster-only script versions used for the diffs (analyze_hic_communities.py, v1/v2/v4 scripts, the cascade scripts) |
| `numbers_test/` | test that the patched `similarity_contact_numbers.py` and `make_numbers_root.sh` reproduce the committed `similarity_contact_numbers.md` (253 lines, identical) |

## 1. The plan, step by step

Every rerun step uses the same script, parameters and seeds (all defaults: `sim_hic_null.py`/`sim_porec_null.py` seed 20261126, `analyze_hic_communities.py` seed 42, `contact_controls_r3m3.py` seed 20261125) as the original job, with paths moved into `$X`.
The REG and FIN sbatch lines are identical except for `$X` and the six exported variables (checked with `diff` on the two dry runs).
Each job gets `--export=ALL,SIMQ=$X,SIMA=$X/analysis/community_based,PHR_TSV=...,SIM_TSV=...,SEQ_COMMS=...,ARM_DIST=...`.

| run | PHR_TSV | SIM_TSV | SEQ_COMMS | ARM_DIST |
|---|---|---|---|---|
| REG | `$P/all-vs-all.1Mb.p95.id95.len.tsv` (md5 47cbaca2, 18,826 rows) | `$P/pggb/hprcv2.1Mb.telo_trimmed.p95.id95/...smooth.final.similarity.tsv.gz` (its arm-pair cache exists, read only) | `$P/similarity/hprcv2.1Mb.subtelo.arm-leiden.communities.tsv` | `$P/similarity/hprcv2.1Mb.subtelo.arm_dist_matrix.tsv` (md5 3db1f608) |
| FIN | `$P/flank5mb/check/out/w500final33.f773342.calls.tsv` (md5 3d020458, 18,794 rows) | `$X/inputs/<name>` symlink to `$P/pggb_final33/pggb/...final33...smooth.final.similarity.tsv.gz` (12,650,369,110 bytes) | the paper file (see "To decide") | `$P/pggb_final33/cascade/arm_dist_matrix.tsv` (md5 10daaa72, paper arm order) |

The steps in order (full commands in `steps_plan.tsv` and `dryrun_*.sbatch_lines.txt`):

1. U2 upstream: `contact_stats.sbatch` on the paper's real matrices, HG002, CHM13, HG002_porec, HG002_cifi at 50 and 20 kb, plus `EXTRA=--flanking-kb 100` for HG002 and CHM13 at 50 kb, into `$X/upstream/`. The HG002 50 kb job runs first. In FIN it streams the 12.6 GB similarity once and writes the cache `$X/inputs/<similarity>.arm_pair_jaccard.tsv`. The other nine wait for it (afterok).
2. S1 + S9: `assemble_upstream.sbatch` links `$X/analysis/community_based/{50000,20000}bp` and `$X/analysis/flanking/50000bp` to the upstream files, copies `$X/{hg002,chm13}_{phr,flank}.bed`, and runs `sim_hic_null.py regions` for HG002 and CHM13.
3. S2, S3, S7a/b, S8, S10a, S10b (added), S11a/b, S12, S4, S14, S15, S17a/b, S18, S20, S21 (7 jobs), S22, S23 (4), S24 (6), S27 (4), S28b-e, S29b-e, S30b-d, S32c/d, S33, S34, S35c, S36c/d, then `numbers_files.sbatch` (S37 inputs) and, in REG only, `check_reg.sbatch` (afterany on all).
4. Dependencies: the original ones where both jobs are rerun (afterok chains, the afterany pairs of S21/S24), plus afterok on every producer whose original ran earlier by hand. Jobs whose original producer is now a symlink (wprof, rerunCiFi, rerunPoreC2) depend on the simulation inputs instead.

Changes to the original chain, each with its reason:

- S10b `simhic13` (2882907, `chm13_null_pk40`) is added. It is superseded for the numbers, but `sim_stats_runs.sh` line 7, `calibrate_runs.sh` lines 8-9/13/15, `calibrate_runs_mapq1.sh` lines 7-8/11 and S4 read it, and they stop without it.
- S16 `calibR` and S28f `wfu_hg002r` are not submitted. They are the rest of runs that failed on the old `calibrate_artefact.py`. With the current version (c, cluster mtime 2026-11-27 20:05 UTC) `calibrate_runs.sh` and `hic_sim_followup.sh` complete. `hic_sim_followup_hg002_rest.sh` would also stop on `corrected_res/hg002_hic_wprof`, which exists after `wfu_hg002`.
- S4 (login node in 2026-11) and S36d (launch not logged) run as batch jobs (`rates_step.sbatch`, and `sbatch unique_bins_sameArms.sh`).
- S3 drops `-w tux05` (that job ran on tux09 after `scontrol update`). `sim_hic_null.sbatch` default is `-p tux -c 48 --exclude=tux06,tux07,tux08,tux09`.
- The tests S13a and S32a are not rerun because the reruns they gate are symlinked.

PHR-independent outputs symlinked from `$Q` (the driver checks that each exists) and the evidence:

| symlink in `$X` | original job | evidence that no PHR, BED or domain file enters it |
|---|---|---|
| `mapq/{HG002,CHM13}.mapq{1,2}.mcool` | 2882731, 2882732 | `hic_mapq_filter.sbatch` reads only `--pairs` (real allValidPairs) and `--sizes` (chrom.sizes), lines 16-28 |
| `profiles/{hg002_hic,chm13_hic,hg002_porec}_whole.{tsv.gz,real_rates.tsv,position.tsv}` | 2889801, 2889806, 2889812 | `make_profiles.sbatch` (v2 = repo) maps real FASTQs to the whole genome (lines 32, 60) and `read_profile.py` takes only SAM/BAM. `$Q` in that script only locates `read_profile.py` |
| `rerun_mapq/cifi/mq{0,1}/cifi.mcool`, `rerun_mapq/porec_v2/mq{0,1}/porec.mcool` | 2887441, 2890449 | `porec_mapq_rerun.sbatch` (v1 for CiFi, v2 for Pore-C) reads raw reads, `HG002.fa.gz`, `chrom.sizes`, `fragments_<enzyme>.bed` (grep for domain, phr, simhic, analysis: none) |
| `armcov/{chm13,hg002}.e1.bedgraph` | 2893546 | `hicPCA` on the paper's mcool at 100 kb (`armcov_partial.sbatch` line 22) |
| `logs/{mapqHG002.2882731,mapqCHM13.2882732,rerun_porec2.2890449,wprof_*,armcov.2893546}.log`, `logs/rerun_cifi.2887441.log.filtered` | the jobs above | read by `sc_collect.sbatch` and `numbers_files.sbatch` under these names |
| `armcov_scripts/`, `uniqbins_scripts/chm13v2.0_cytobands_allchrs.bed` | - | cytobands (md5 1db3de2e = repo `data/`) |

Not symlinked, rerun although partly PHR-independent: the error-rate tables (`errrate2_*`, `errrate5_*`) hold real and simulated rows in one `rates.tsv`. The simulated rows draw reads from the domains. The real rows are compared separately in the REG check.

Original elapsed times (sacct, UTC log) give the critical path: upstream (REG about 40 s per contact_stats run: 5 min 39 s for the 9 runs of 2882800) -> simfa (27 s) -> simporec (1 h 48 min) -> fu_porec2 (3 h 28 min) -> cres_porec_mq0 (58 min) -> porec_mq0_wprof (1 h 23 min), about 7.5 h of run time plus queue waits. The FIN cache stream of the 12.6 GB similarity table has no measured time (not found).

## 2. PHR-dependent upstream inputs and their REG reproduction

All of them come from `analyze_hic_communities.py` (`/moosefs/guarracino/HPRCv2/scripts/community/analyze_hic_communities.py`, md5 a65ca4ef, the version in every 2026-11 log, called by `contact_stats.sbatch`).
The local copies under Dropbox and `restructure-backup-2026-11-14` differ (md5 4cc88eac, without `--arm-filter`). I used the cluster copy, `cluster_copies/analyze_hic_communities.py`.

- PHR BED `<sample>_subtelomeric_regions.bed`: step 1 of `main()` (lines 1538-1577), before any matrix is read. `make_phr_regions` (lines 312-398) keeps rows of `--phr-tsv` whose sample name equals the part of `--sample` before the first `_` (so HG002_porec and HG002_cifi give the HG002 BED), skips `.` arms, chromosome = column 3 before `:` plus `_PATERNAL`/`_MATERNAL` for haplotype 1/2, start = window start from column 1 + columns 4-5, label with `--per-haplotype`. `contact_stats.sbatch` always passes `--per-haplotype` (line 27).
- Flank BED: the same call with `--flanking-kb 100` (`EXTRA` in `contact_stats.sbatch`), `make_phr_flanking_regions` (lines 401-489), 100 kb centromere-ward.
- `<prefix>_phr_pair_correlation.tsv`: step 6d (lines 1964-2075) when `--phr-similarity` is set. Inputs: the arm-pair mean Jaccard of `--phr-similarity`, from the cache `<SIM_TSV>.arm_pair_jaccard.tsv` if it exists (else streamed and the cache written next to SIM_TSV), restricted to arms with a PHR in the BED, and `hic_contact` = mean contact between the haplotype arms in `--matrix` at `--resolution`. `calibrate_artefact.py` reads only `arm_a`, `arm_b`, `mean_jaccard` (lines 69-73), and every HG002 calibration (Hi-C, Pore-C, CiFi) reads `hg002_phr_pair_correlation.tsv`. The `$A` copies were written 2026-03-29 03:37-03:44 UTC, a day before the BEDs (2026-03-30 21:51-21:55 UTC).
- Domains and regions: `sim_hic_null.py regions PHR_BED FLANK_BED $HC/<S>/chrom.sizes OUT` (default `--max-s 500000`).
- Extended FASTA: `extract_loci_fasta.sbatch --fasta $HC/<S>/<S>.fa.gz --regions $X/<s>_null.regions.txt --out $X/<s>_null.ext.fa.gz` (samtools 1.19, bgzip -l 9).

Local reproduction (files copied to `upstream_check/in/`, functions taken from the cluster copy by `upstream_check/tools/make_beds.py`):

| file | REG md5 | original md5 | FIN md5 |
|---|---|---|---|
| hg002 PHR BED (77 windows) | 0269d7b8 | 0269d7b8 (`$A`, `$Q/hg002_phr.bed`) | fe2a9bda (= `pggb_final33/cascade/stats/HG002_hic_50000/hg002_subtelomeric_regions.bed`) |
| chm13 PHR BED (38) | 1072a180 | 1072a180 | 751de352 |
| hg002 flank BED | d86a556e | d86a556e (`flanking/50000bp`, `$Q/hg002_flank.bed`) | 63bd1558 |
| chm13 flank BED | f1299b9d | f1299b9d | 62d8f398 |
| hg002_null.domains.tsv / regions.txt | dce990f8 / 00eba730 | dce990f8 / 00eba730 | c612671f / 9eaf6c70 |
| chm13_null.domains.tsv / regions.txt | 8e84be9b / fde2bf9c | 8e84be9b / fde2bf9c | efc7fa99 / 66768d71 |
| hg002_phr_pair_correlation.tsv columns arm_a, arm_b, mean_jaccard, n_pairs | 803 pairs, 41 arms, identical in content and order | `$A` (md5 5f916698, full file also reproduced by 2882800) | made in the run |
| chm13_phr_pair_correlation.tsv same columns | 688 pairs, 38 arms, identical | `$A` (md5 ca10270f) | made in the run |

The final set changes 4 HG002 ends (chr13_PATERNAL_q and chr17_MATERNAL_q start 5 kb earlier, chr18_PATERNAL_p ends 5 kb later, chr7_PATERNAL_q starts 5 kb later: PHR total 13,885,000 -> 13,895,000 bp, extended domains 60,085,000 -> 60,095,000 bp) and 2 CHM13 ends (chr6_q 5 kb longer, chr7_q 5 kb shorter: totals unchanged at 6,840,000 and 29,640,000 bp).
The final calls table writes `self_chr` without coordinates (`chr10` instead of `chr10:134254995-134754994`). `analyze_hic_communities.py` keeps only the part before `:`, `contact_controls_r3m3.py` and `arm_covariates.py` parse the `seq` column, so the format change has no effect (the cascade BED above agrees).
The extended FASTA md5 for REG must be 334c5653 (HG002) and c06f494c (CHM13). It is not computed locally because it needs the 3 Gb assemblies.

## 3. Hard-coded paths: file, line (repo HEAD e2112d8) and change

Change style: `Q=${SIMQ:-<old>}` and `A=${SIMA:-<old community_based>}/50000bp`, so every original command keeps its meaning when the variables are unset. All in `patch/scripts_hic.patch`.

| file | line(s) | hard-coded | change |
|---|---|---|---|
| mapq_stats_runs.sh | 5 | Q, A (community_based root) | `SIMQ`, `SIMA` |
| sim_stats_runs.sh | 5 | Q | `SIMQ` |
| calibrate_runs.sh | 6 | Q, A | `SIMQ`, `SIMA` |
| calibrate_runs_mapq1.sh | 5 | Q, A | same |
| calibrate_runs_rest.sh | 5 | Q, A | same (not submitted) |
| chm13_rl150_followup.sh | 6 | Q, A | same |
| hic_sim_followup.sh | 10 | Q, A | same |
| hic_sim_followup_hg002_rest.sh | 5, 6 | D=simhic/null_wprof_pk40, Q, A | `D=$Q/null_wprof_pk40`, `SIMQ`, `SIMA` (not submitted) |
| porec_sim_followup.sh | 8 | Q, A | same |
| rerun_followup.sh | 10 | Q, A | same |
| porec_mq0_realistic.sbatch | 13 | Q, A | same |
| corrected_stats.sbatch | 18 | Q | `SIMQ` |
| corrected_res_stats.sbatch | 17 | Q | `SIMQ` |
| hic_error_rate.sbatch | 17 | Q (domains, ext FASTA, sim_hic_null.py) | `SIMQ` |
| porec_error_rate.sbatch | 19 | Q | `SIMQ` |
| rebalance_stats.sbatch | 17 | Q | `SIMQ` |
| make_profiles.sbatch | 21 | Q (read_profile.py location only) | `SIMQ` (not rerun) |
| sc_collect.sbatch | 18 | Q, A (community_based root) | `SIMQ`, `SIMA` |
| sc_collect.sbatch | 40, 41, 43, 45 | job-ID logs rerun_cifi.2887441, rerun_followup_cifi.2887971, the 7 simulation logs, mapqHG002.2882731/mapqCHM13.2882732 | `SC_LOG_RERUN_CIFI`, `SC_LOG_FU_CIFI`, `SC_SIM_LOGS`, `SC_MAPQ_LOGS`, defaults = the 2026-11 names. The driver sets `SC_SIM_LOGS` and `SC_LOG_FU_CIFI` to the new job IDs; the two symlinked logs keep their names |
| armcov_partial.sbatch | 16; 27, 32, 39, 42, 45; 40 | Q, A; `$SD/all-vs-all...` and `$SD/hprcv2...arm_dist_matrix.tsv`; regression `cmp` against `$SD/contact_controls_r3m3.$m.tsv` | `SIMQ`, `SIMA`; `CALLS=${PHR_TSV:-$SD/...}`, `DIST=${ARM_DIST:-$SD/...}` with md5 logged; `REF=${CC_REF_DIR:-$SD}` and the cmp runs only when the reference exists, else a log line |
| unique_bins.sbatch | 16; 40-41 | Q, A; `$SD` calls and arm distances | `SIMQ`, `SIMA`; `CALLS`, `DIST` as above (the line-45 cmp is unchanged; FIN gets `uniqbins_scripts/contact_controls_r3m3.inter.tsv -> $X/armcov5/base.inter.tsv`) |
| unique_bins_sameArms.sh | 10-11 | `$SD` calls and arm distances | `CALLS`, `DIST` |
| similarity_contact_numbers.py | 159 | log keys simporec.2882915, wsim_porec.2889814, simcifi.2882916 | `job(name)` finds the one key `<name>.<id>` in sim_log_lines.tsv and stops if there are 0 or 2+. Output on the committed files: identical (253 lines) |
| contact_stats.sbatch | 21-24 | already `${SIM_TSV:-...}` etc. | none |
| sim_hic_null.sbatch 20, sim_porec_null.sbatch 22, porec_mapq_rerun.sbatch 26, extract_loci_fasta.sbatch 13 | | `$HC/<S>`, tools | none (reference data, not run outputs) |

Script names that the chain scripts call inside `$Q`: `hic_sim_followup.sh` line 12 and `chm13_rl150_followup.sh` line 8 call `$Q/sim_hic_rates.v2.py`. The driver stages the repo `sim_hic_rates.py` under that name (md5 98ca05bf = cluster `sim_hic_rates.v2.py`), so no line changes.

Cluster copy vs repo (from `script_md5_compare.tsv` and my diffs of the copies in `cluster_copies/`):

| script | cluster | repo (used now) | effect for these calls |
|---|---|---|---|
| contact_stats.sbatch | 89bad72a | 666fcb2a | env overrides, EXTRA and a longer log line only, defaults identical |
| hic_error_rate | v2 ae35ce66 (errrate2), v4 81243748 (errrate5) | v5 ba131192 | for `--fastq FILE`, skip 0 and one file, v5 reads the same real and simulated reads (diff checked). v2 -> v5 adds mate/skip/profile |
| porec_error_rate | v2 6eb864a4 (errrate2_porec/cifi) | v3 156c0dbb | `--n > 0` without `--profile`: same commands |
| rerun_followup.sh | v1 40021c32 (fu_cifi) | v2 ea78f7d7 | with one argument: same commands and output names |
| porec_mapq_rerun.sbatch | v1 2025409e (CiFi) | v2 b113c749 | not rerun (symlinked) |
| make_profiles.sbatch | 99fd3487 (superseded) | v2 88a87b12 | not rerun (symlinked) |
| sim_hic_rates.py | v1 ba91490a | = cluster v2 98ca05bf | v2 was used in 2026-11 |
| sim_hic_null.py, sim_porec_null.py | rewritten 2026-11-27 16:25 / 15:56 UTC | = cluster now | jobs 2882447, 2882907, 2887477, 2882915, 2882916, errrate2_*, errrate5_* ran before the rewrite (older version not preserved; inventory reads the no-profile draw order as unchanged, untested) |
| calibrate_artefact.py | version a (not in git), b (deddebf), c | c (9bc04d2) | b vs c differ only for pairs of two ends without a scale (b stopped). Output columns identical |
| subtract_artefact.py | rewritten 2026-11-27 05:23 UTC | = cluster now | after the self-test 2887917 |

## 4. Driver and dry run

On octopus01 (bash 5.0.3):

```
bash /home/guarracino/simrerun_src_20261206/run_simchain.sh reg /home/guarracino/simrerun_src_20261206 --dry-run
bash /home/guarracino/simrerun_src_20261206/run_simchain.sh fin /home/guarracino/simrerun_src_20261206 --dry-run
```

Without `--dry-run` the same command stages and submits. It refuses an existing `$X` and `$X` = simhic, checks every input, symlink target and source script, and in FIN checks that `pggb_final33/communities/arm.arm-leiden.communities.tsv` has the same 41 arms, partition and labels as the paper file. Every write goes through one function `w` that prints instead of running in dry-run mode. Submitted jobs are listed in `$X/jobs.tsv` (key, job ID, name, log, dependency), inputs in `$X/inputs/run_inputs.tsv`, script md5s in `$X/inputs/scripts.md5`.
Dry runs at 2026-12-06 20:33 UTC (13:33 MST): exit 0 for both, REG 152 `DRY:` lines (70 sbatch), FIN 151 (69 sbatch, no check job). `squeue -u guarracino` afterwards showed only jobs of other work (graphstats33, flankstats33, sat5fwd/rev, pggbcpp-chimp, fig1atl10). Neither run directory exists.

## 5. Checks

REG vs simhic: `check_reg.sbatch` (submitted by the driver, afterany on all jobs) runs `check_reg.py $Q $X` and writes `$X/check_vs_simhic/report.tsv`. It compares every regular file of the rerun (symlinks, logs, staged scripts and PDFs skipped) with its original: `upstream/<S>_<R>/F` with `$P/analysis/human/community_based/<R>bp/F`, `upstream/flank_<S>_50000/F` with `analysis/human/flanking/50000bp/F`, everything else with the same path in `$Q`. mcool files are compared pixel by pixel at 5 kb, because cooler writes a creation date into every file. The job fails if a "must" file differs or if a file the numbers script needs is missing.

Must be byte-identical (same script version, same inputs, deterministic):
- the BEDs, domains, regions (already shown locally), the extended FASTAs (334c5653, c06f494c);
- `upstream/HG002_50000/*.tsv` and `.bed` (reproduced by 2882800);
- `mapq/stats_*`, `rerun_mapq/{cifi,porec_v2}/stats_*` (real matrices), `rebalance/*`, `repro_hg002_hic_50kb_rebuilt/`;
- the realistic chain: `null_wprof_pk40`, `chm13_null_wprof_pk40`, `porec_null_wprof` (sim outputs, stats), `errrate6_*`, `calib/*_wprof*`, `corrected_res/*_wprof`, `corrected_res/hg002_porec_mq0_wprof`;
- `armcov5/*.tsv`, `uniqbins5/*.tsv`, and in `sc_sources` everything except the items below;
- the real-read rows of every `errrate*/rates.tsv`.

May differ (the report gives the reason per file):
- the clean simulations and everything downstream: `null_pk40`, `chm13_null_pk40`, `chm13_null_rl150`, `porec_null_rk20`, `cifi_null_rk20` (simulator rewritten after those jobs started, 2882447 ran with `condatools/porec/1.0`), their `calib/` and `corrected_res/` outputs, `corrected/` (also `subtract_artefact.py` rewritten after the self-test), the `sc_sources` copies of them;
- `null_pk40/stats_*` (2882739/40 used the hicexplorer 3.7.4 python);
- the other upstream tables and their `sc_sources/global_test/paper_*` copies (the 2026-03-30 command is not identified, only HG002 Hi-C 50 kb was reproduced);
- simulated rows of `errrate2_*` and `errrate5_*`;
- `sc_sources/sim_log_lines.tsv` (job IDs and timestamps, compared after removing them), `sc_sources/errrate/` (REG lacks the superseded errrate_, errrate3, errrate4 tables), `armcov5`/`uniqbins5` `.txt` logs.
- calibrations: outputs of version a (2887451) are not reproducible by code (a is not preserved). b and c write identical files when the original run completed.

End to end for REG: `numbers_files.sbatch` writes `$X/numbers_files/` (212 repository names from `numbers_map.tsv`, built from the md5 matches in `local_to_cluster.tsv`; `rerun_porec.compare.txt` from this run's fu_porec2 log, `rerun_porec.log.filtered` from the symlinked `rerun_porec2.2890449.log`). Then locally:

```
scp -r octopus01:/moosefs/guarracino/HPRCv2/PHR_III/simhic_reg_paper/numbers_files /tmp/reg_numbers_files
bash cluster_src/make_numbers_root.sh /tmp/reg_numbers_files /tmp/reg_root /home/guarracino/git/phrs cluster_src/hic/similarity_contact_numbers.py
diff /tmp/reg_root/paper_prep/manuscript_revision/similarity_contact_numbers.md /home/guarracino/git/phrs/paper_prep/manuscript_revision/similarity_contact_numbers.md
```

FIN into the numbers: the same two commands with the FIN directory. Inside the chain the only job-ID dependencies are the four `sc_collect.sbatch` log lines (set by the driver) and line 159 of `similarity_contact_numbers.py` (patched). Not made by this chain, still paper-set in the root unless replaced:
- `paper_prep/_brainstorming/matched_sd_control/hg002_phr_regions.bed` (md5 0269d7b8 = paper HG002 PHR BED): use `HG002_PHR_BED=$FIN/hg002_phr.bed`;
- `data/human_HG002_porec_20000bp_seqlevel.tsv` (paper per-pair Jaccard, made by `sequence_hic_correlation.py` with the PHR FASTA index): the final one would be `pggb_final33/cascade/seqlevel/HG002_porec_20000bp_seqlevel.tsv` from job graphstats33 (2953894, running since 19:39 UTC; at 20:12 UTC only the HG002_hic tables existed), passed as `SEQLEVEL_PORec20`. This is the only place where the final PHR FASTA index `hprcv2.1Mb.telo_trimmed.p95.id95.final33.fa.gz.fai` enters;
- `matched_sd_control/*` (matched SD control) and the `$M = $P/matched_sd` files that `sc_collect.sbatch` copies (sd pairs tables, CHM13 duplication graph, `chm13_phr_loci_50kb.tsv` from `chm13_msd_cen_c0.5.pairs.tsv`): their PHR loci come from the paper set, chain not inventoried;
- `clean28_contact/*` and `data/clean28/*` (the graph without 28 ends, superseded by final33), `scripts/hic/contact_controls_r3m3.inter.txt` (partial Mantel of the paper set; FIN's equivalent is `$FIN/armcov5/base.inter.*`).
