#!/bin/bash
# Scoring of the N=18 mapping filter (step 5 of fig5_similarity_s.sbatch, sweepga --scoring) on the pedigree scan v1.3.2, with whole query
# chromosomes and with 2 Mb pieces. The scan of the paper is N=10 MODES=whole with ani. Same steps otherwise: fig5_similarity_s.sbatch (N=18),
# cenfix_sim.sbatch with each query's own centromere mask, p1_post.sbatch main. New roots v132/wholecmp/scoring/<SCORING>_<MODE>.
# usage: [N=18] [MODES="whole piece"] bash wholecmp_scoring.sh SCORING...   (sweepga scorings: ani, length, length-ani, log-length-ani, matches)
#   N = mappings kept per query and target in step 5 (N:N); roots <SCORING>_<MODE> for N=18, <SCORING>_n<N>_<MODE> otherwise
set -euxo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; V=$D/v132; SC=$V/scripts; M=$V/cenfix/masks
EXC=--exclude=octopus05,octopus06,octopus07
log () { echo "[$(date '+%F %T %Z')] $*" >&2; }
declare -A J; N=${N:-18}; MODES=${MODES:-whole piece}; NT=; [ $N = 18 ] || NT=_n$N
for S in "$@"; do for mode in $MODES; do
  R=$V/wholecmp/scoring/${S}${NT}_$mode; ssh -n octopus01 test ! -e $R
  ssh -n octopus01 "mkdir -p $R/logs $R/own && ln -s $V/inputs $R/own/inputs && ln -s $V/merqury $R/own/merqury && ln -s $V/n18_rel131 $R/own/n18_rel131 && cp -r $SC $R/own/scripts"
  deps=
  for t in pat:PAN027pat_vs_PAN011_joint:8 mat:PAN027mat_vs_PAN010_joint:4 kid:PAN028mat_vs_PAN027_joint:8; do IFS=: read -r T CID K <<< "$t"
    if [ $mode = whole ]; then RAW=$V/whole_$T/raw_paf/$CID.frequency32.piece300000000.batches$K.paf.gz; else RAW=$V/out_$T/raw_paf/$CID.frequency32.piece2000000.batches$K.paf.gz; fi
    ssh -n octopus01 test -s $RAW
    [ $N = 18 ] || ssh -n octopus01 "mkdir -p $R/chm13/n18/$T/filtered_paf && ln -s $CID.${N}to${N}.paf.gz $R/chm13/n18/$T/filtered_paf/$CID.18to18.paf.gz"  # cenfix_sim.sbatch reads CID.18to18.paf.gz
    J[$S$NT.$mode.sim.$T]=$(ssh -n octopus01 sbatch --parsable -D $R -p tux,highmem $EXC -J sc_${S}${NT}_${mode}_sim_$T -o $R/logs/sim_$T.%j.log \
      $SC/fig5_similarity_s.sbatch $CID $V/inputs $RAW $R/chm13/n18/$T $S /home/erikg/.cargo/bin/sweepga "\"''\"" $N)
    J[$S$NT.$mode.own.$T]=$(ssh -n octopus01 sbatch --parsable -D $R -p tux,highmem $EXC -d afterok:${J[$S$NT.$mode.sim.$T]} -J sc_${S}${NT}_${mode}_own_$T -o $R/logs/own_$T.%j.log \
      $V/cenfix/scripts/cenfix_sim.sbatch $CID $V/inputs $R/chm13/n18/$T $M/$T.own_cen.bed $R/own/n18/$T)
    deps=$deps:${J[$S$NT.$mode.own.$T]}; done
  J[$S$NT.$mode.post]=$(ssh -n octopus01 sbatch --parsable -D $R -d afterok$deps -J sc_${S}${NT}_${mode}_post -o $R/logs/post.%j.log \
    $SC/p1_post.sbatch main $R/own 1,3,4,5,7,9,12,14,15,18,21,22,X $D/release_v1.3.2 v132 $D/annot_v132 $V/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.754.tsv)
  log "$S N=$N $mode submitted, post ${J[$S$NT.$mode.post]}"; done; done
for k in "${!J[@]}"; do printf "%s\t%s\t%s\n" "$(date -Is)" "$k" "${J[$k]}"; done | sort -k2 | tee -a $HERE/submitted.tsv
