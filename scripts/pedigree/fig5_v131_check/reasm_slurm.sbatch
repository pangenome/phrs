#!/bin/bash
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
# One local-reassembly region per array task on the octopus/tux Slurm cluster (user 2026-12-12: go faster, use octopus and tux).
# Task i takes line i (1-based) of LIST (rows HAP CHR START END START132 END132) and runs reasm_local.sh UL=1 on the cores Slurm gives;
# writes the same DONE/FAILED lines as reasm_worker.sh, so reasm_round.sh counts both. Submitted by reasm_round.sh.
# usage: sbatch --array=1-N -p PART -o logs/reasm_round.NAME.wslurm.%a.log reasm_slurm.sbatch LIST PAD
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; L=$1; P=$2; C=$(taskset -cp $$ | awk '{print $NF}')
log(){ echo "[$(date -Is)] $*"; }
read -r h ch s e s2 e2 <<< "$(sed -n ${SLURM_ARRAY_TASK_ID}p $L)"; [ -n "$e2" ] || { log "ERROR no line $SLURM_ARRAY_TASK_ID in $L"; exit 1; }
log "region $h $ch v1.3.1 $s-$e (v1.3.2 $s2-$e2) on $(hostname) cores $C, job $SLURM_JOB_ID task $SLURM_ARRAY_TASK_ID"
UL=1 bash scripts_tmp/reasm_local.sh "$h" $ch $s $e $P $C > "logs/reasm.${h/\#/_}.$ch.$s.ul.log" 2>&1 && log "DONE region $h $ch $s" || { log "FAILED region $h $ch $s (see logs/reasm.${h/\#/_}.$ch.$s.ul.log)"; exit 1; }
