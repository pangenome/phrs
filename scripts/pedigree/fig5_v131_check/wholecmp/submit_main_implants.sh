#!/bin/bash
# Test of the scan of the paper with planted exchanges, all jobs: controls without planted stretches for the father and the daughter (the one for the mother gave the 26 runs of the paper), then 80 planted stretches of
# 10, 20 and 40 kb per transmission, from the acrocentric arms and (ENDS=1) from the other chromosome ends, the same planted children as in the test of the second scan
set -euxo pipefail
V=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132; S=$V/wholecmp/scripts_main; cd $S; date; md5sum $S/*
for t in pat kid; do sbatch --nice=200 -J pedmain_ctl_$t main_implant.sbatch $t 0 0 1 $S; done
for l in 20000 10000 40000; do for t in pat mat kid; do
  sbatch --nice=300 -J pedmain_${t}_$l main_implant.sbatch $t $l 80 1 $S
  ENDS=1 IDIR=implants_ends sbatch --nice=300 -J pedends_${t}_$l main_implant.sbatch $t $l 80 1 $S
done; done
squeue -u $USER -h -o "%i %j %T" | grep ped
