#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 1
#SBATCH --mem=2G
#SBATCH -t 0:10:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
# KID.m check on the cluster (the kidcheck phase of run_p1.sh, as a job so that main can wait on it): KID.m = the PAN028 haplotype
# with the higher identity to SELF on each chromosome; fails unless the hap2 list equals EXPECTED.
# usage: sbatch kid_check.sbatch KID_PHASE_TSV EXPECTED (comma list, e.g. chr1,chr3,...)
set -euxo pipefail
T=$1; E=$2
echo "[$(date -Is)] host $(hostname) table $T ($(wc -l < $T) lines) expected $E"
L=$(awk -F'\t' 'NR > 1 {split($1, k, "#"); c = k[3]; if ($4 > b[c "#" k[2]]) b[c "#" k[2]] = $4; ch[c] = 1}
    END {for (c in ch) if (b[c "#2"] > b[c "#1"]) print c}' $T | sort -V | paste -sd,)
echo "[$(date -Is)] KID.m hap2: $L"
[ "$L" = "$E" ] || { echo "ERROR KID.m list differs from expected ($E)"; exit 1; }
echo "[$(date -Is)] DONE"
