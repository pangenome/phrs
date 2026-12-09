# M6: mouse satellite-masked rerun, status 2026-12-09

User approval 2026-12-09: redo the mouse sequence-vs-contact stage analysis with satellite masked (referee #1, major point 6).
Scripts: scripts/mouse/satmask/ (mantel_satmask.py, rm_to_mask.py, seqlevel_masked.py, gate.sbatch, mask.sbatch, call.sbatch, contact.sbatch).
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

## Masked rerun: not run yet

On octopus the four jobs (2978661 RepeatMasker probe, 2978677 gate, 2978684 unmasked control call, 2978694 empty-mask contact regression) were pending on priority, with the gate estimated to start 2026-12-12 10:51 UTC.
On lambda01 (2026-12-09 17:58 UTC) the steps cannot run: the guix daemon is down (guix shell: failed to connect to /var/guix/daemon-socket/socket), and neither RepeatMasker, TRF, python cooler nor the R packages tidyverse, igraph and optparse are installed system-wide or as built store items (a store profile with the R packages exists), and gfaffix (needed by pggb) is missing from the original path /moosefs/guarracino/tools_for_genotyping/GFAffix/target/release.
The satellite annotation needs RepeatMasker (or TRF) with a mouse library, which only the octopus compute nodes can provide through guix.
