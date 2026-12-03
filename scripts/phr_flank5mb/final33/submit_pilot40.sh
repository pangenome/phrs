#!/bin/bash
# Cost pilot for -F 0.01 on all 500 kb targets: 40 random non-X/Y-p targets (seed 11), paper call and -F 0.01, same split settings as 2925217
set -euxo pipefail
cd /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/xpF
F=/moosefs/guarracino/HPRCv2/PHR_III/hprcv2.1Mb.telo_500kb_trimmed.fa.gz
sbatch -J pil40p -c 16 -p allnodes -t 01:00:00 --exclude=octopus05,octopus06,octopus07 --array=1-40%20 ../flank5mb_wfmash_split.sbatch --flanks $F --targets targets_pilot40.txt --parts 4 --parallel 4 --out-dir pilot40_paper
sbatch -J pil40F -c 16 -p allnodes -t 01:00:00 --exclude=octopus05,octopus06,octopus07 --array=1-40%20 ../flank5mb_wfmash_split.sbatch --flanks $F --targets targets_pilot40.txt --parts 4 --parallel 4 --out-dir pilot40_F001 --extra "-F 0.01"
