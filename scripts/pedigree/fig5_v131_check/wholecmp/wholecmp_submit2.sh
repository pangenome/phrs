#!/bin/bash
# Whole-query-chromosome version of the two controls of the pedigree scan: the released v1.3.1 paternal scan and the two permuted
# parent-child pairs. Alignment (fig5_align_chunk.sbatch --piece 300000000, 8 batches in 4 group jobs + join), fig5_similarity_s.sbatch
# usage: bash wholecmp_submit2.sh [SKIP=NAME:OWN_JOB as env, for a row already submitted]
# (N=18), cenfix_sim.sbatch with the query's own centromere mask, cenfix_runs.sbatch. New dirs under v132/wholecmp.
set -euxo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; V=$D/v132; C=$V/wholecmp; SC=$V/scripts; M=$V/cenfix/masks
EXC=--exclude=octopus05,octopus06,octopus07,octopus11
log () { echo "[$(date '+%F %T %Z')] $*" >&2; }
declare -A J; RUNS=(); SKIP=${SKIP:-}
# NAME CID INPUTS_DIR MASK OWN_OUT RUNS_OUT
while read -r N CID IN MASK OWN RO; do
  if [ "${SKIP%%:*}" = $N ]; then J[own.$N]=${SKIP#*:}; RUNS+=($CID:$IN:$OWN:$RO); log "$N already submitted, own job ${J[own.$N]}"; continue; fi
  ssh -n octopus01 "test ! -e $C/out_$N && test ! -e $OWN && test -s $IN/$CID.query.fa && test -s $MASK"
  dep=
  for g in 0,4 1,5 2,6 3,7; do
    j=$(ssh -n octopus01 sbatch --parsable -D $C -c 16 --mem=128G $EXC -J wc_al_${N}_g${g//,/_} -o $C/logs/al_${N}_g${g//,/_}.%j.log \
      $SC/fig5_align_chunk.sbatch --cid $CID --in $IN --out $C/out_$N --freq 32 --piece 300000000 --batches 8 --groups $g); dep=$dep:$j; J[al.$N.g$g]=$j; done
  J[join.$N]=$(ssh -n octopus01 sbatch --parsable -D $C -c 16 --mem=128G $EXC -d afterok$dep -J wc_al_${N}_join -o $C/logs/al_${N}_join.%j.log \
    $SC/fig5_align_chunk.sbatch --cid $CID --in $IN --out $C/out_$N --freq 32 --piece 300000000 --batches 8)
  J[sim.$N]=$(ssh -n octopus01 sbatch --parsable -D $C -p tux,highmem $EXC -d afterok:${J[join.$N]} -J wc_sim_$N -o $C/logs/sim_$N.%j.log \
    $SC/fig5_similarity_s.sbatch $CID $IN $C/out_$N/raw_paf/$CID.frequency32.piece300000000.batches8.paf.gz $C/chm13/n18_$N ani /home/erikg/.cargo/bin/sweepga "\"''\"" 18)
  J[own.$N]=$(ssh -n octopus01 sbatch --parsable -D $C -p tux,highmem $EXC -d afterok:${J[sim.$N]} -J wc_own_$N -o $C/logs/own_$N.%j.log \
    $V/cenfix/scripts/cenfix_sim.sbatch $CID $IN $C/chm13/n18_$N $MASK $OWN)
  RUNS+=($CID:$IN:$OWN:$RO); log "$N join ${J[join.$N]} sim ${J[sim.$N]} own ${J[own.$N]}"
done <<EOF
rel131pat PAN027pat_vs_PAN011_joint $D/inputs_v131/ $M/rel131pat.own_cen.bed $C/rel131_own/n18_rel131/pat $C/rel131_own/runs_rel131/pat
shufpat PAN027pat_vs_PAN010_joint $V/inputs_perm/ $M/pat.own_cen.bed $C/permuted_own/PAN027pat_vs_PAN010_joint $C/permuted_own/PAN027pat_vs_PAN010_joint/runs
shufmat PAN027mat_vs_PAN011_joint $V/inputs_perm/ $M/mat.own_cen.bed $C/permuted_own/PAN027mat_vs_PAN011_joint $C/permuted_own/PAN027mat_vs_PAN011_joint/runs
EOF
J[runs]=$(ssh -n octopus01 sbatch --parsable -D $C -d afterok:${J[own.rel131pat]}:${J[own.shufpat]}:${J[own.shufmat]} -J wc_runs2 -o $C/logs/runs2.%j.log \
  $V/cenfix/scripts/cenfix_runs.sbatch $SC "${RUNS[@]}")
for k in "${!J[@]}"; do printf "%s\t%s\t%s\n" "$(date -Is)" "$k" "${J[$k]}"; done | sort -k2 | tee -a $HERE/submitted.tsv
