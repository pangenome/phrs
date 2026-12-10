# M6: mouse satellite-masked rerun, status 2026-12-10

User approval 2026-12-09: redo the mouse sequence-vs-contact stage analysis with satellite masked (referee #1, major point 6).
Scripts: scripts/mouse/satmask/ (mantel_satmask.py, exact_sparse.py, rm_to_mask.py, seqlevel_masked.py, satmask_env.sh, gate.sbatch, mask.sbatch, call.sbatch, contact.sbatch, dist.sbatch, submit_*.sh).
All Mantel numbers of this note: scripts/mouse/satmask/mantel_all_summary.tsv (n arm pairs, arm pairs with similarity above 0, rho, permutation p, exact p where computed, null 95% interval).
Outputs: /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask/ (octopus jobs) and satmask/lambda01/ (lambda01 runs), never the original mouse_T2T files.

## The published arm-level Mantel rho is not reproducible

scripts/hic/mantel_mouse_d_m5.py ranks with argsort(argsort()), which breaks ties in an arbitrary order.
In the pachytene 20 kb test, 129 of the 344 arm pairs have sequence similarity 0, so the rank order of those pairs, and the rho, depend on the numpy build.
With the same inputs (data/mouse_*_phr_*bp_seqlevel.tsv unchanged since commit bf1604f, similarity_1Mb/mouse.dist_matrix.tsv unchanged since 2026-03-31) the pachytene 20 kb rho is 0.6259 in the published JSON, 0.5942 with numpy 1.26.4, 0.6198 with numpy 2.0.2 to 2.4.1 on x86_64, and 0.6289 with average ranks for ties.
mantel_satmask.py therefore uses average ranks (scipy rankdata), which is deterministic, and also prints the argsort value.

| stage, resolution | published (argsort) | average ranks | argsort, numpy 2.4.1 x86_64 |
|---|---|---|---|
| leptotene 20 kb | 0.4074 | 0.3991 | 0.4138 |
| leptotene 50 kb | 0.2882 | 0.3357 | 0.3331 |
| zygotene 20 kb | 0.5785 | 0.5813 | 0.5607 |
| zygotene 50 kb | 0.3369 | 0.3217 | 0.3333 |
| pachytene 20 kb | 0.6259 | 0.6289 | 0.6198 |
| pachytene 50 kb | 0.3130 | 0.3616 | 0.3668 |
| diplotene 20 kb | 0.3282 | 0.3301 | 0.3430 |
| diplotene 50 kb | 0.3043 | 0.3356 | 0.3023 |

All have permutation p = 1/10,001 (10,000 permutations, seed 20260518), n = 344 arm pairs (319 at diplotene 50 kb).
With average ranks the 20 kb maximum stays at pachytene (0.6289, zygotene 0.5813).

## Software without guix (2026-12-09)

The guix daemon socket was refused on the octopus compute nodes, so no step uses guix shell.
R 4.5.0 with tidyverse 2.0.0, cluster 2.1.8.1, igraph 2.1.4 and optparse 1.7.5 comes from the existing store profile /gnu/store/0hfxwjm2jip5i3ydmyy60w44cy466283-profile.
No store item has a built python-cooler, so python 3.12.13 with cooler 0.10.4, numpy 1.26.4, pandas 3.0.3, scipy 1.17.1 and matplotlib 3.8.4 comes from the conda env /moosefs/guarracino/condatools/hicexplorer/3.7.4.
No store item has RepeatMasker, so RepeatMasker 4.2.4 with rmblastn 2.17.1, TRF 4.10.0-rc.2, HMMER 3.4 and the Dfam 4.0 famdb (curated partitions 0 and 1, no RepBase) comes from the conda env /moosefs/guarracino/condatools/repeatmasker/4.2.4.
We chose Dfam 4.0 alone (release 2026-05-22, CC0) over adding RepBase, because it is public and reproducible without a licence and its curated library already has the mouse satellites GSAT_MM, SYNREP_MM, MMSAT4, MurSAT1, IMPB_01, ZP3AR and CENSAT_MC (famdb lineage of Mus musculus checked in job 2981705).
The versions of the old guix shell environment are not recorded, so the regression tests below are the check that the new versions give the same results.
/gnu is local to each node and the paths were checked on octopus02 only, so every job is pinned to octopus02.

## Regression

The gate (job 2981709) rebuilt the published arm-level distance matrix with R 4.5.0 with a maximum absolute difference of 0.0 over 729 cells, and the 8 published contact tables byte-identical.
The empty-mask run of seqlevel_masked.py (job 2981710) reproduced the 8 published tables with maximum absolute difference 0.0 in jaccard, raw and normalised contact and bin count, and the Mantel test on them gives the average-rank values above to 4 decimals.
The unmasked control PHR call (job 2982180) reproduced the published PHR table byte-identical (49 PHRs) and the 20,690 pggb input mappings (14,421 B6 plus 6,269 CAST, as job 1691805).
Its pggb graph is not byte-identical to the published one: 1,462 of 2,401 PHR pairs differ in jaccard similarity, by at most 0.021, and the arm-level distance matrix differs by at most 0.0074 (mean 0.0001).
The cause of these differences is not tested.
With this rebuilt distance matrix the Mantel rho on the published tables differs from the published-matrix value by at most 0.0002 (pachytene 20 kb 0.6287 against 0.6289).

Two bugs in the first chain were found and fixed, and their outputs (satmask/control_v3, masked_v2, contact_sat_maskedphr, contact_sat025_maskedphr_v2, contact_sat090_maskedphr_v2) are invalid.
First, pggb sets timer=$(which time) under set -e and octopus02 has no /usr/bin/time, so pggb exited without a message (job 2979401), fixed with GNU time 1.9 from the store.
Second, call.sbatch appended the two wfmash runs to one file with >>, and the second run replaced the first instead of appending (the mechanism inside wfmash is not tested): job 2982111 shows 14,421 lines after the B6 run and 6,269 after the CAST run, so pggb received only the CAST mappings.
call.sbatch now writes one file per target set and joins them, as the original pipeline.

## Satellite annotation

RepeatMasker 4.2.4 (species Mus musculus, job 2981711, 56 minutes) on the 78 trimmed 1 Mb flanks annotates satellite (class Satellite) over 37,006,182 bp after merging overlaps.
The p-arm flanks are 95.89% satellite (36,953,966 of 38,537,859 bp), the q-arm flanks 0.14% (52,216 of 38,543,134 bp), and 38 of the 39 p-arm flanks are more than half satellite.
By family, GSAT_MM (major satellite) covers 24,245,211 bp and SYNREP_MM (minor satellite) 17,103,777 bp before merging, and the other satellite families (IMPB_01, CENSAT_MC, MMSAT4, ZP3AR) together cover less than 50 kb.
Of the 49 published PHRs, 39 lie on p-arm flanks and 10 on q-arm flanks, and of the 27 arms of the published distance matrix 20 are p arms and 7 are q arms.

## Masked results

Masking the sequence (satellite hard-masked to N before the PHR call, job 2982181) leaves 12 PHRs on 9 arms (3 p arms: chr7_p, chr11_p, chr18_p, each a 10 to 75 kb region at the telomere end of the flank, and 6 q arms).
Only 3 of the 35 arm pairs with contact data then have sequence similarity above 0 (chr7_p with chr11_q, chr7_p with chrX_q, chr11_q with chrX_q), so the masked-sequence tests rest on these 3 pairs against 32 tied pairs.
For these tests exact_sparse.py enumerates every placement of the nonzero similarity values (39,270 for 3 of 35 pairs), and the exact p agrees with the permutation p (masked sequence, pachytene 20 kb: rho 0.4447, permutation p 0.0014, exact p 0.0014).
Masking the contact drops every 20 or 50 kb bin whose satellite fraction is at least the threshold (0.25, 0.5 or 0.9) and averages the balanced contact over the remaining bins, and a PHR pair without a remaining bin is dropped.

In the tables, each cell is rho (permutation p with 10,000 permutations and seed 20260518, then arm pairs / arm pairs with similarity above 0), and * marks fewer than 20 arm pairs.
Columns: none = published tables and distance matrix, contact X = contact masked at threshold X with the published distance matrix, sequence = masked distance matrix with the published tables, both = masked distance matrix with contact masked at the threshold, computed on the masked PHRs.
The null 95% intervals are in mantel_all_summary.tsv.

### All arm pairs

| stage | none | contact 0.25 | contact 0.5 | contact 0.9 | sequence | both, 0.25 | both, 0.5 | both, 0.9 |
|---|---|---|---|---|---|---|---|---|
| leptotene 20 kb | +0.399 (p 0.0001, 344/215) | +0.429 (p 0.0001, 167/83) | +0.804 (p 0.0001, 318/195) | +0.739 (p 0.0001, 344/215) | +0.435 (p 0.0017, 35/3) | +0.414 (p 0.0041, 35/3) | +0.414 (p 0.0041, 35/3) | +0.445 (p 0.0011, 35/3) |
| leptotene 50 kb | +0.336 (p 0.0001, 344/215) | +0.213 (p 0.0418, 65/21) | +0.257 (p 0.0138, 77/27) | +0.556 (p 0.0001, 344/215) | +0.407 (p 0.0044, 35/3) | +0.456 (p 0.0003, 35/3) | +0.466 (p 0.0003, 35/3) | +0.466 (p 0.0003, 35/3) |
| zygotene 20 kb | +0.581 (p 0.0001, 344/215) | +0.409 (p 0.0001, 167/83) | +0.807 (p 0.0001, 318/195) | +0.690 (p 0.0001, 344/215) | +0.414 (p 0.0034, 35/3) | +0.364 (p 0.0128, 35/3) | +0.364 (p 0.0128, 35/3) | +0.394 (p 0.0064, 35/3) |
| zygotene 50 kb | +0.322 (p 0.0001, 344/215) | +0.029 (p 0.4068, 65/21) | +0.113 (p 0.1560, 77/27) | +0.570 (p 0.0001, 344/215) | +0.320 (p 0.0311, 35/3) | +0.310 (p 0.0370, 35/3) | +0.349 (p 0.0205, 35/3) | +0.349 (p 0.0205, 35/3) |
| pachytene 20 kb | +0.629 (p 0.0001, 344/215) | +0.402 (p 0.0001, 167/83) | +0.790 (p 0.0001, 318/195) | +0.722 (p 0.0001, 344/215) | +0.445 (p 0.0014, 35/3) | +0.414 (p 0.0042, 35/3) | +0.414 (p 0.0042, 35/3) | +0.445 (p 0.0014, 35/3) |
| pachytene 50 kb | +0.362 (p 0.0001, 344/215) | +0.214 (p 0.0441, 65/21) | +0.275 (p 0.0086, 77/27) | +0.599 (p 0.0001, 344/215) | +0.388 (p 0.0099, 35/3) | +0.426 (p 0.0032, 35/3) | +0.446 (p 0.0018, 35/3) | +0.446 (p 0.0018, 35/3) |
| diplotene 20 kb | +0.330 (p 0.0001, 344/215) | +0.413 (p 0.0001, 167/83) | +0.801 (p 0.0001, 318/195) | +0.734 (p 0.0001, 344/215) | +0.404 (p 0.0054, 35/3) | +0.394 (p 0.0071, 35/3) | +0.394 (p 0.0071, 35/3) | +0.424 (p 0.0020, 35/3) |
| diplotene 50 kb | +0.336 (p 0.0001, 319/195) | +0.261 (p 0.0154, 65/21) | +0.299 (p 0.0041, 77/27) | +0.599 (p 0.0001, 319/195) | +0.390 (p 0.0094, 35/3) | +0.430 (p 0.0033, 35/3) | +0.450 (p 0.0016, 35/3) | +0.450 (p 0.0016, 35/3) |

### p-p arm pairs

| stage | none | contact 0.25 | contact 0.5 | contact 0.9 | sequence | both, 0.25 | both, 0.5 | both, 0.9 |
|---|---|---|---|---|---|---|---|---|
| leptotene 20 kb | -0.056 (p 0.7796, 190/190) | +0.143 (p 0.1298, 66/66) | +0.486 (p 0.0001, 171/171) | +0.222 (p 0.0017, 190/190) | undefined (n 3) | undefined (n 3) | undefined (n 3) | undefined (n 3) |
| leptotene 50 kb | +0.013 (p 0.4268, 190/190) | -0.085 (p 0.6017, 10/10)* | -0.280 (p 0.8464, 15/15)* | +0.335 (p 0.0001, 190/190) | undefined (n 3) | undefined (n 3) | undefined (n 3) | undefined (n 3) |
| zygotene 20 kb | +0.395 (p 0.0001, 190/190) | +0.175 (p 0.0782, 66/66) | +0.450 (p 0.0001, 171/171) | +0.166 (p 0.0120, 190/190) | undefined (n 3) | undefined (n 3) | undefined (n 3) | undefined (n 3) |
| zygotene 50 kb | +0.310 (p 0.0001, 190/190) | -0.340 (p 0.8381, 10/10)* | -0.312 (p 0.8764, 15/15)* | +0.351 (p 0.0001, 190/190) | undefined (n 3) | undefined (n 3) | undefined (n 3) | undefined (n 3) |
| pachytene 20 kb | +0.306 (p 0.0001, 190/190) | +0.187 (p 0.0699, 66/66) | +0.469 (p 0.0001, 171/171) | +0.232 (p 0.0010, 190/190) | undefined (n 3) | undefined (n 3) | undefined (n 3) | undefined (n 3) |
| pachytene 50 kb | +0.128 (p 0.0406, 190/190) | -0.243 (p 0.7605, 10/10)* | -0.280 (p 0.8455, 15/15)* | +0.387 (p 0.0001, 190/190) | undefined (n 3) | undefined (n 3) | undefined (n 3) | undefined (n 3) |
| diplotene 20 kb | -0.196 (p 0.9962, 190/190) | +0.181 (p 0.0715, 66/66) | +0.455 (p 0.0001, 171/171) | +0.206 (p 0.0026, 190/190) | undefined (n 3) | undefined (n 3) | undefined (n 3) | undefined (n 3) |
| diplotene 50 kb | +0.028 (p 0.3637, 171/171) | -0.067 (p 0.5759, 10/10)* | -0.272 (p 0.8379, 15/15)* | +0.494 (p 0.0001, 171/171) | undefined (n 3) | undefined (n 3) | undefined (n 3) | undefined (n 3) |

### q-q arm pairs

| stage | none | contact 0.25 | contact 0.5 | contact 0.9 | sequence | both, 0.25 | both, 0.5 | both, 0.9 |
|---|---|---|---|---|---|---|---|---|
| leptotene 20 kb | +0.549 (p 0.0053, 21/4) | +0.549 (p 0.0053, 21/4) | +0.549 (p 0.0053, 21/4) | +0.549 (p 0.0053, 21/4) | +0.247 (p 0.2674, 15/1)* | +0.247 (p 0.2674, 15/1)* | +0.247 (p 0.2674, 15/1)* | +0.247 (p 0.2674, 15/1)* |
| leptotene 50 kb | +0.248 (p 0.1444, 21/4) | +0.248 (p 0.1444, 21/4) | +0.248 (p 0.1444, 21/4) | +0.248 (p 0.1444, 21/4) | +0.371 (p 0.1285, 15/1)* | +0.371 (p 0.1285, 15/1)* | +0.371 (p 0.1285, 15/1)* | +0.371 (p 0.1285, 15/1)* |
| zygotene 20 kb | +0.523 (p 0.0085, 21/4) | +0.523 (p 0.0087, 21/4) | +0.523 (p 0.0085, 21/4) | +0.523 (p 0.0085, 21/4) | +0.062 (p 0.4686, 15/1)* | +0.062 (p 0.4686, 15/1)* | +0.062 (p 0.4686, 15/1)* | +0.062 (p 0.4686, 15/1)* |
| zygotene 50 kb | +0.381 (p 0.0445, 21/4) | +0.381 (p 0.0445, 21/4) | +0.381 (p 0.0445, 21/4) | +0.381 (p 0.0445, 21/4) | +0.186 (p 0.3251, 15/1)* | +0.186 (p 0.3251, 15/1)* | +0.186 (p 0.3251, 15/1)* | +0.186 (p 0.3251, 15/1)* |
| pachytene 20 kb | +0.538 (p 0.0056, 21/4) | +0.538 (p 0.0058, 21/4) | +0.538 (p 0.0056, 21/4) | +0.538 (p 0.0056, 21/4) | +0.247 (p 0.2662, 15/1)* | +0.247 (p 0.2662, 15/1)* | +0.247 (p 0.2662, 15/1)* | +0.247 (p 0.2662, 15/1)* |
| pachytene 50 kb | +0.400 (p 0.0367, 21/4) | +0.400 (p 0.0367, 21/4) | +0.400 (p 0.0367, 21/4) | +0.400 (p 0.0367, 21/4) | +0.371 (p 0.1346, 15/1)* | +0.371 (p 0.1346, 15/1)* | +0.371 (p 0.1346, 15/1)* | +0.371 (p 0.1346, 15/1)* |
| diplotene 20 kb | +0.542 (p 0.0055, 21/4) | +0.542 (p 0.0056, 21/4) | +0.542 (p 0.0055, 21/4) | +0.542 (p 0.0055, 21/4) | +0.124 (p 0.4077, 15/1)* | +0.124 (p 0.4077, 15/1)* | +0.124 (p 0.4077, 15/1)* | +0.124 (p 0.4077, 15/1)* |
| diplotene 50 kb | +0.266 (p 0.1263, 21/4) | +0.266 (p 0.1263, 21/4) | +0.266 (p 0.1263, 21/4) | +0.266 (p 0.1263, 21/4) | +0.372 (p 0.1351, 15/1)* | +0.372 (p 0.1351, 15/1)* | +0.372 (p 0.1351, 15/1)* | +0.372 (p 0.1351, 15/1)* |

### p-q arm pairs

| stage | none | contact 0.25 | contact 0.5 | contact 0.9 | sequence | both, 0.25 | both, 0.5 | both, 0.9 |
|---|---|---|---|---|---|---|---|---|
| leptotene 20 kb | +0.372 (p 0.0001, 133/21) | -0.105 (p 0.8223, 80/13) | +0.470 (p 0.0001, 126/20) | +0.534 (p 0.0001, 133/21) | +0.560 (p 0.0032, 17/2)* | +0.560 (p 0.0032, 17/2)* | +0.560 (p 0.0032, 17/2)* | +0.560 (p 0.0032, 17/2)* |
| leptotene 50 kb | +0.378 (p 0.0001, 133/21) | +0.301 (p 0.0401, 34/7) | +0.337 (p 0.0170, 41/8) | +0.457 (p 0.0001, 133/21) | +0.490 (p 0.0164, 17/2)* | +0.561 (p 0.0043, 17/2)* | +0.560 (p 0.0043, 17/2)* | +0.560 (p 0.0043, 17/2)* |
| zygotene 20 kb | +0.423 (p 0.0001, 133/21) | -0.157 (p 0.9223, 80/13) | +0.386 (p 0.0001, 126/20) | +0.481 (p 0.0001, 133/21) | +0.560 (p 0.0044, 17/2)* | +0.560 (p 0.0044, 17/2)* | +0.560 (p 0.0044, 17/2)* | +0.560 (p 0.0044, 17/2)* |
| zygotene 50 kb | +0.350 (p 0.0002, 133/21) | +0.139 (p 0.2323, 34/7) | +0.232 (p 0.0721, 41/8) | +0.463 (p 0.0001, 133/21) | +0.420 (p 0.0485, 17/2)* | +0.420 (p 0.0488, 17/2)* | +0.455 (p 0.0320, 17/2)* | +0.455 (p 0.0320, 17/2)* |
| pachytene 20 kb | +0.425 (p 0.0001, 133/21) | -0.136 (p 0.8828, 80/13) | +0.413 (p 0.0001, 126/20) | +0.509 (p 0.0001, 133/21) | +0.560 (p 0.0040, 17/2)* | +0.560 (p 0.0040, 17/2)* | +0.560 (p 0.0040, 17/2)* | +0.560 (p 0.0040, 17/2)* |
| pachytene 50 kb | +0.383 (p 0.0001, 133/21) | +0.273 (p 0.0573, 34/7) | +0.322 (p 0.0222, 41/8) | +0.464 (p 0.0001, 133/21) | +0.455 (p 0.0329, 17/2)* | +0.490 (p 0.0175, 17/2)* | +0.525 (p 0.0092, 17/2)* | +0.525 (p 0.0092, 17/2)* |
| diplotene 20 kb | +0.305 (p 0.0002, 133/21) | -0.089 (p 0.7830, 80/13) | +0.413 (p 0.0001, 126/20) | +0.510 (p 0.0001, 133/21) | +0.560 (p 0.0048, 17/2)* | +0.560 (p 0.0048, 17/2)* | +0.560 (p 0.0048, 17/2)* | +0.560 (p 0.0048, 17/2)* |
| diplotene 50 kb | +0.319 (p 0.0001, 127/20) | +0.313 (p 0.0397, 34/7) | +0.373 (p 0.0100, 41/8) | +0.462 (p 0.0001, 127/20) | +0.461 (p 0.0304, 17/2)* | +0.461 (p 0.0283, 17/2)* | +0.496 (p 0.0152, 17/2)* | +0.496 (p 0.0152, 17/2)* |

The q-q arm pairs give the same rho at every contact threshold because the q-arm flanks have almost no satellite bins.
In the unmasked q-q test 17 of the 21 arm pairs have similarity 0, and the exact p over all 143,640 placements of the 4 nonzero values agrees with the permutation p (pachytene 20 kb 0.0056 for both).
The size of rho changes with the contact threshold (all arm pairs, 20 kb: 0.40 to 0.43 at 0.25, 0.79 to 0.81 at 0.5, 0.69 to 0.74 at 0.9), and the reason for these changes is not tested.

## Open

Partial check (2026-12-10): on the same 318 arm pairs kept at threshold 0.5 (20 kb), Mantel with the unmasked contact gives 0.388/0.566/0.621/0.335 and with the satellite-dropped contact 0.804/0.807/0.790/0.801 (leptotene to diplotene, 2,000 permutations, seed 20260518), so the rise comes from the contact values of the same arm pairs, not from dropping 26 arm pairs.
Which bins or arm pairs move the contact values is not tested.
The difference between the rebuilt and the published pggb graph is not explained.
