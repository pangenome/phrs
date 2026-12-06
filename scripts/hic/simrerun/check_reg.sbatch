#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 2
#SBATCH -t 06:00:00
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# Regression check of the paper-PHR-set rerun against simhic (check_reg.py: bytes, or pixels for mcool files; must/may
# classes); read only on both; report in REG/check_vs_simhic/report.tsv. Runs after every job of the chain (afterany), so a
# failed job shows up as missing or different files.
# usage: sbatch check_reg.sbatch ORIG REG
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
ORIG=$1; REG=$2; PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3
echo "[$(date -Is)] host $(hostname); ORIG $ORIG; REG $REG; check_reg.py md5 $(md5sum < $REG/check_reg.py | cut -c1-32)"
[ -s $REG/jobs.tsv ] && awk -F'\t' 'NR > 1 {print $2}' $REG/jobs.tsv | paste -sd, | xargs -I{} sacct -n -X -j {} -o JobID,JobName%28,State,ExitCode,Elapsed
$PY $REG/check_reg.py $ORIG $REG $REG/check_vs_simhic
echo "[$(date -Is)] done"
