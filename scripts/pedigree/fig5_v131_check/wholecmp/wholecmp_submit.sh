#!/bin/bash
# Pedigree scan v1.3.2 from alignments made with whole query chromosomes (v132/whole_{pat,kid,mat}, fig5_align_chunk.sbatch --piece 300000000)
# instead of 2 Mb pieces. Same steps and scripts as cenfix/: fig5_similarity_s.sbatch (steps 5-7, N=18, the paper uses N=10 from wholecmp_scoring.sh),
# cenfix_sim.sbatch with each query's own centromere mask, p1_post.sbatch main. New root v132/wholecmp, nothing existing is written.
# The released v1.3.1 paternal scan (n18_rel131) is linked unchanged.
set -euxo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; V=$D/v132; C=$V/wholecmp
EXC=--exclude=octopus05,octopus06,octopus07,octopus11
log () { echo "[$(date '+%F %T %Z')] $*" >&2; }
ssh octopus01 test ! -e $C || { echo "ERROR $C exists" >&2; exit 1; }
ssh octopus01 "mkdir -p $C/logs $C/own && cp -r $V/scripts $C/own/scripts && ln -s $V/inputs $C/own/inputs && ln -s $V/merqury $C/own/merqury && ln -s $V/n18_rel131 $C/own/n18_rel131"
ssh octopus01 "cd $V && md5sum scripts/fig5_similarity_s.sbatch scripts/p1_post.sbatch cenfix/scripts/cenfix_sim.sbatch cenfix/masks/pat.own_cen.bed cenfix/masks/mat.own_cen.bed cenfix/masks/kid.own_cen.bed" >&2
declare -A J
for t in pat:PAN027pat_vs_PAN011_joint:8 mat:PAN027mat_vs_PAN010_joint:4 kid:PAN028mat_vs_PAN027_joint:8; do IFS=: read -r T CID K <<< "$t"
  RAW=$V/whole_$T/raw_paf/$CID.frequency32.piece300000000.batches$K.paf.gz; ssh octopus01 test -s $RAW
  J[sim.$T]=$(ssh octopus01 sbatch --parsable -D $C -p tux,highmem $EXC -J wc_sim_$T -o $C/logs/sim_$T.%j.log \
    $V/scripts/fig5_similarity_s.sbatch $CID $V/inputs $RAW $C/chm13/n18/$T ani /home/erikg/.cargo/bin/sweepga "\"''\"" 18)
  J[own.$T]=$(ssh octopus01 sbatch --parsable -D $C -p tux,highmem $EXC -d afterok:${J[sim.$T]} -J wc_own_$T -o $C/logs/own_$T.%j.log \
    $V/cenfix/scripts/cenfix_sim.sbatch $CID $V/inputs $C/chm13/n18/$T $V/cenfix/masks/$T.own_cen.bed $C/own/n18/$T)
  log "$T sim ${J[sim.$T]} own ${J[own.$T]}"; done
J[post]=$(ssh octopus01 sbatch --parsable -D $C -d afterok:${J[own.pat]}:${J[own.mat]}:${J[own.kid]} -J wc_post -o $C/logs/post.%j.log \
  $V/scripts/p1_post.sbatch main $C/own 1,3,4,5,7,9,12,14,15,18,21,22,X $D/release_v1.3.2 v132 $D/annot_v132 $V/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.754.tsv)
for k in "${!J[@]}"; do printf "%s\t%s\t%s\n" "$(date -Is)" "$k" "${J[$k]}"; done | sort -k2 | tee -a $HERE/submitted.tsv
