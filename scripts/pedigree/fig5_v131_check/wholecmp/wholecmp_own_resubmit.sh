#!/bin/bash
# Resubmit the own-mask step and the post step of wholecmp_scoring.sh runs with N != 18, whose own-mask jobs failed because
# cenfix_sim.sbatch reads CID.18to18.paf.gz (a link CID.18to18.paf.gz -> CID.<N>to<N>.paf.gz is now in each filtered_paf/).
# usage: bash wholecmp_own_resubmit.sh N:TRANSMISSION[,TRANSMISSION...][:KEEP_OWN_JOB,...] ...   (TRANSMISSION in pat, mat, kid)
set -euxo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; V=$D/v132; SC=$V/scripts; M=$V/cenfix/masks
EXC=--exclude=octopus05,octopus06,octopus07
declare -A CIDS=([pat]=PAN027pat_vs_PAN011_joint [mat]=PAN027mat_vs_PAN010_joint [kid]=PAN028mat_vs_PAN027_joint)
for spec in "$@"; do IFS=: read -r N TS KEEP <<< "$spec"; R=$V/wholecmp/scoring/ani_n${N}_whole; deps=${KEEP:+:${KEEP//,/:}}
  for T in ${TS//,/ }; do C=${CIDS[$T]}; ssh -n octopus01 "test -s $R/chm13/n18/$T/filtered_paf/$C.18to18.paf.gz && test ! -e $R/own/n18/$T"
    j=$(ssh -n octopus01 sbatch --parsable -D $R -p tux,highmem $EXC -J sc_ani_n${N}_whole_own2_$T -o $R/logs/own2_$T.%j.log $V/cenfix/scripts/cenfix_sim.sbatch $C $V/inputs $R/chm13/n18/$T $M/$T.own_cen.bed $R/own/n18/$T)
    deps=$deps:$j; printf "%s\tani_n%s.whole.own2.%s\t%s\n" "$(date -Is)" $N $T $j | tee -a $HERE/submitted.tsv; done
  j=$(ssh -n octopus01 sbatch --parsable -D $R -d afterok$deps -J sc_ani_n${N}_whole_post2 -o $R/logs/post2.%j.log \
    $SC/p1_post.sbatch main $R/own 1,3,4,5,7,9,12,14,15,18,21,22,X $D/release_v1.3.2 v132 $D/annot_v132 $V/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.754.tsv)
  printf "%s\tani_n%s.whole.post2\t%s\n" "$(date -Is)" $N $j | tee -a $HERE/submitted.tsv; done
