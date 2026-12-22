#!/bin/bash
#SBATCH -J plantexact -c 24 --mem=80G -t 1:00:00 -p allnodes
#SBATCH -x octopus02,octopus05,octopus06,octopus07,tux05
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/conv_threshold_check/logs/plantexact.%j.log
# Planted tracts of the final setting (plant_final/bench, 200 tasks) scanned again with the exact-comparison conversion_scan.py, scored with plant_eval.py
set -euxo pipefail
R=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns; H=$R/conv_threshold_check; PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3; O=$H/plant_exact; [ ! -e $O ]
date; W=/scratch/guarracino/tmp/phrs/plantexact.$SLURM_JOB_ID; mkdir -p $W; trap 'rc=$?; rm -r $W; echo "exit status $rc"' EXIT
cp $R/plant_final/bench/*.plants.tsv $W/; ls $R/plant_final/bench/*.paf.gz | wc -l; export H PY W R
ls $R/plant_final/bench/*.paf.gz | xargs -P 24 -I{} bash -c 'set -euo pipefail; b=$(basename {} .paf.gz); $PY $H/conversion_scan.py {} --out $W/$b.b2000 2> $W/$b.scan.log'
ls $W | sed 's/.*_[0-9]*\.//' | sort | uniq -c; mkdir -p $O; cp $W/*.tracts.tsv $W/*.plants.tsv $O/; date
