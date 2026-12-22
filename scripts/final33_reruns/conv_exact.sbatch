#!/bin/bash
#SBATCH -J convexscan -c 1 --mem=12G -t 4:00:00 -p allnodes
#SBATCH -x octopus02,octopus05,octopus06,octopus07,octopus08,octopus09,octopus11,tux05
#SBATCH -N 1
# Conversion scan with the exact comparison at the 0.25% threshold (conversion_scan.py): chunk N of 200 of the final PAFs (same chunks and staging as conv.sbatch final); must differ from the published bin table only in bins at the threshold.
set -euxo pipefail
N=$SLURM_ARRAY_TASK_ID; R=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns; H=$R/conv_threshold_check; PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3
hostname; date; [ ! -e $H/scan/chunk_$N.bins.tsv ]; df -BG /scratch
W=/scratch/guarracino/tmp/phrs/convexact.$SLURM_JOB_ID; mkdir -p $W; trap 'rc=$?; rm -r $W; echo "exit status $rc"' EXIT
awk -v n=$N -v k=200 '(NR - n) % k == 0' $R/lists/final.list > $W/src.txt
bash $R/scripts/stage_pafs.sh $W/src.txt /moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/keep18794.txt $W/paf 1
while read f; do echo $W/paf/$(basename $f); done < $W/src.txt > $W/local.txt
time $PY $H/conversion_scan.py --list $W/local.txt --out $W/chunk_$N 2> $W/scan.log; grep -i total $W/scan.log
cut -f1-12 $W/chunk_$N.bins.tsv | cmp - <(cut -f1-12 $R/final/conversion/scan/chunk_$N.bins.tsv); echo "columns 1-12 identical to the published table"
paste <(cut -f13 $R/final/conversion/scan/chunk_$N.bins.tsv) $W/chunk_$N.bins.tsv | awk -F'\t' 'NR > 1 && $1 != $14 {n[$1 ">" $14]++} END {for (k in n) print "CHANGED", k, n[k]}'
mkdir -p $H/scan; cp $W/chunk_$N.bins.tsv $W/chunk_$N.tracts.tsv $H/scan/; cp $W/scan.log $H/scan/chunk_$N.log; date
