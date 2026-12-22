#!/bin/bash
# The two controls of the pedigree scan (released v1.3.1 paternal scan, two permuted parent-child pairs) on whole query chromosomes, with the
# N:N mapping filter (N=18 by default) scored by SCORING (sweepga --scoring); the alignments are those of wholecmp_submit2.sh (joins given by ID).
# Same steps as there: fig5_similarity_s.sbatch, cenfix_sim.sbatch with the query's own centromere mask, cenfix_runs.sbatch. Roots v132/wholecmp/scoring/<SCORING>[_n<N>]_whole_controls.
# usage: [N=18] [DONE="SCORING.NAME:OWN_JOB ..."] bash wholecmp_controls_scoring.sh SCORING...   (DONE: control rows already submitted, reused by their own-mask job)
set -euxo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; V=$D/v132; C=$V/wholecmp; SC=$V/scripts; M=$V/cenfix/masks
EXC=--exclude=octopus05,octopus06,octopus07
declare -A JOIN=([rel131pat]=2995582 [shufpat]=2995589 [shufmat]=2995596) J DN; for x in ${DONE:-}; do DN[${x%%:*}]=${x#*:}; done
N=${N:-18}; NT=; [ $N = 18 ] || NT=_n$N
for S in "$@"; do R=$C/scoring/${S}${NT}_whole_controls; ssh -n octopus01 "mkdir -p $R/logs"; RUNS=(); deps=
  while read -r K CID IN MASK OWN RO; do
    RAW=$C/out_$K/raw_paf/$CID.frequency32.piece300000000.batches8.paf.gz
    if [ -n "${DN[$S.$K]:-}" ]; then j=${DN[$S.$K]}; deps=$deps:$j; RUNS+=($CID:$IN:$R/$OWN:$R/$RO); continue; fi
    ssh -n octopus01 "test ! -e $R/chm13/n18_$K"
    [ $N = 18 ] || ssh -n octopus01 "mkdir -p $R/chm13/n18_$K/filtered_paf && ln -s $CID.${N}to${N}.paf.gz $R/chm13/n18_$K/filtered_paf/$CID.18to18.paf.gz"  # cenfix_sim.sbatch reads CID.18to18.paf.gz
    if ssh -n octopus01 "squeue -h -j ${JOIN[$K]} 2>/dev/null | grep -q ."; then dj="-d afterok:${JOIN[$K]}"; else ssh -n octopus01 test -s $RAW; dj=; fi  # join finished: its PAF must exist
    j=$(ssh -n octopus01 sbatch --parsable -D $R -p tux,highmem $EXC $dj -J cs_${S}${NT}_sim_$K -o $R/logs/sim_$K.%j.log \
      $SC/fig5_similarity_s.sbatch $CID $IN $RAW $R/chm13/n18_$K $S /home/erikg/.cargo/bin/sweepga "\"''\"" $N); J[$S.sim.$K]=$j
    j=$(ssh -n octopus01 sbatch --parsable -D $R -p tux,highmem $EXC -d afterok:$j -J cs_${S}${NT}_own_$K -o $R/logs/own_$K.%j.log \
      $V/cenfix/scripts/cenfix_sim.sbatch $CID $IN $R/chm13/n18_$K $MASK $R/$OWN); J[$S.own.$K]=$j; deps=$deps:$j; RUNS+=($CID:$IN:$R/$OWN:$R/$RO)
  done <<EOF
rel131pat PAN027pat_vs_PAN011_joint $D/inputs_v131/ $M/rel131pat.own_cen.bed rel131_own/n18_rel131/pat rel131_own/runs_rel131/pat
shufpat PAN027pat_vs_PAN010_joint $V/inputs_perm/ $M/pat.own_cen.bed permuted_own/PAN027pat_vs_PAN010_joint permuted_own/PAN027pat_vs_PAN010_joint/runs
shufmat PAN027mat_vs_PAN011_joint $V/inputs_perm/ $M/mat.own_cen.bed permuted_own/PAN027mat_vs_PAN011_joint permuted_own/PAN027mat_vs_PAN011_joint/runs
EOF
  J[$S.runs]=$(ssh -n octopus01 sbatch --parsable -D $R -d afterok$deps -J cs_${S}${NT}_runs -o $R/logs/runs.%j.log $V/cenfix/scripts/cenfix_runs.sbatch $SC "${RUNS[@]}")
done
for k in "${!J[@]}"; do printf "%s\t%s\t%s\n" "$(date -Is)" "controls$NT.$k" "${J[$k]}"; done | sort -k2 | tee -a $HERE/submitted.tsv
