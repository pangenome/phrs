#!/bin/bash
# Pedigree scan v1.3.2 with each query assembly's own centromere mask (cen_mask.py) instead of the CHM13-coordinate mask.
# Two roots under washu_v131/v132/cenfix (new; nothing existing is written):
#   repro: steps 6-7 with the original CHM13 mask (chm13-annotations.bed), to show the steps reproduce the v1.3.2 run
#   own  : steps 6-7 with MASKS/T.own_cen.bed
# then the unchanged post step (v132/scripts/p1_post.sbatch main: drawn runs, Merqury rates, run statistics) in each root.
# usage: bash cenfix_submit.sh MASK_DIR   (MASK_DIR = local cen_mask.py output: pat/mat/kid.own_cen.bed, logs)
set -euxo pipefail
M=$1; HERE=$(cd "$(dirname "$0")" && pwd)
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; V=$D/v132; C=$V/cenfix
EXC=--exclude=octopus05,octopus06,octopus07,octopus11
log () { echo "[$(date '+%F %T %Z')] $*" >&2; }
ssh octopus01 test ! -e $C || { echo "ERROR $C exists" >&2; exit 1; }
ssh octopus01 mkdir -p $C/scripts $C/masks $C/logs
scp -q $HERE/cenfix_sim.sbatch $HERE/cen_mask.py octopus01:$C/scripts/
scp -q $M/pat.own_cen.bed $M/mat.own_cen.bed $M/kid.own_cen.bed $M/cen_windows.tsv $M/chm13_rule_fit.tsv $M/cen_mask.log octopus01:$C/masks/
for r in repro own; do
  ssh octopus01 "mkdir -p $C/$r && cp -r $V/scripts $C/$r/scripts && ln -s $V/inputs $C/$r/inputs && ln -s $V/merqury $C/$r/merqury && ln -s $V/n18_rel131 $C/$r/n18_rel131"
done
( cd $HERE && md5sum cenfix_sim.sbatch cen_mask.py; cd $M && md5sum pat.own_cen.bed mat.own_cen.bed kid.own_cen.bed ) | sort -k2 > $M/local.md5
ssh octopus01 "cd $C/scripts && md5sum cenfix_sim.sbatch cen_mask.py; cd $C/masks && md5sum pat.own_cen.bed mat.own_cen.bed kid.own_cen.bed" | sort -k2 | diff - $M/local.md5
declare -A J
for t in pat:PAN027pat_vs_PAN011_joint mat:PAN027mat_vs_PAN010_joint kid:PAN028mat_vs_PAN027_joint; do T=${t%%:*}; CID=${t#*:}
  for r in repro own; do
    [ $r = repro ] && BED=/moosefs/erikg/phrs/data/chm13-annotations.bed || BED=$C/masks/$T.own_cen.bed
    J[$r.$T]=$(ssh octopus01 sbatch --parsable -D $C -p tux,highmem $EXC -J cenfix_${r}_$T -o $C/logs/sim_${r}_$T.%j.log \
      $C/scripts/cenfix_sim.sbatch $CID $V/inputs $V/n18/$T $BED $C/$r/n18/$T)
    log "sim $r $T job ${J[$r.$T]}"; done; done
for r in repro own; do
  J[post.$r]=$(ssh octopus01 sbatch --parsable -D $C -d afterok:${J[$r.pat]}:${J[$r.mat]}:${J[$r.kid]} -J cenfix_post_$r -o $C/logs/post_$r.%j.log \
    $V/scripts/p1_post.sbatch main $C/$r 1,3,4,5,7,9,12,14,15,18,21,22,X $D/release_v1.3.2 v132 $D/annot_v132 $V/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.754.tsv)
  log "post $r job ${J[post.$r]}"; done
for k in "${!J[@]}"; do printf "%s\t%s\t%s\n" "$(date -Is)" "$k" "${J[$k]}"; done | sort -k2 | tee -a $HERE/submitted.tsv
