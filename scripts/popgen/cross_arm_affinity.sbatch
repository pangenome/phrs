#!/usr/bin/env bash
#SBATCH --job-name=xarmaff
#SBATCH --partition=allnodes
#SBATCH --exclude=octopus05,octopus06,octopus07
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=12:00:00
# Cross-arm affinity from an odgi similarity table, read from node /scratch. usage: sbatch cross_arm_affinity.sbatch SIM_GZ COMMUNITIES OUT_TSV
set -euxo pipefail
SIM=$1; COMM=$2; OUT=$3
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
W=/scratch/guarracino/tmp/phrs/xarmaff.$SLURM_JOB_ID
trap 'echo "exit $? $(date "+%F %T %Z")"; rm -rf "$W"' EXIT
echo "start $(date '+%F %T %Z') host $(hostname) SIM $SIM COMM $COMM OUT $OUT"; df -h /scratch | tail -1
test ! -e "$OUT"; mkdir -p "$W"
cp "$SIM" "$W/sim.tsv.gz"; ls -l "$SIM" "$W/sim.tsv.gz"
$PY "${SCRIPT_DIR:?}/cross_arm_affinity.py" "$W/sim.tsv.gz" "$COMM" "$W/out.tsv"
cp "$W/out.tsv" "$OUT"; wc -l "$OUT"
echo "done $(date '+%F %T %Z')"
