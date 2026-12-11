#!/bin/bash
#SBATCH -J satmask_wftest
#SBATCH -p allnodes
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH -t 00:30:00
#SBATCH -w octopus02
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask/logs/%x.%j.log
# Reproduce the lost B6 mappings: wfmash output appended with >> versus written with > per target set.
set -euxo pipefail
W=/scratch/guarracino/tmp/phrs/satmask_wftest.$SLURM_JOB_ID; mkdir -p $W; trap 'rm -rf $W' EXIT; cd $W
WF=/moosefs/guarracino/pggb_wfmash023/wfmash/build/bin/wfmash; P=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask/control_v3/mouse.telo_trimmed.p95.id95.fa.gz
for h in 'B6#1#' 'CAST#2#'; do $WF -p 90 -s 1000 -l 3000 -n 10 -k 15 -Y '#' -T "$h" --lower-triangular --hg-filter 1.0,0,99.9 -t 8 $P 2>/dev/null > sep.${h%%#*}.paf; done
echo "separate files: B6 $(wc -l < sep.B6.paf) CAST $(wc -l < sep.CAST.paf)"
for h in 'B6#1#' 'CAST#2#'; do $WF -p 90 -s 1000 -l 3000 -n 10 -k 15 -Y '#' -T "$h" --lower-triangular --hg-filter 1.0,0,99.9 -t 8 $P 2>/dev/null >> app.paf; echo "after $h appended file has $(wc -l < app.paf) lines"; done
