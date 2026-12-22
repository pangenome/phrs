#!/bin/bash
#SBATCH -J pedcheck -c 8 --mem=60G -t 2:00:00 -p allnodes -x tux05,octopus02,octopus05,octopus06,octopus07
# usage: sbatch -o LOG runs_direct_check.sbatch OUT_TSV NAME=RUNS_TSV=QUERY_FA=TARGET_FA ...   (see runs_direct_check.py)
set -euxo pipefail
export MM=/gnu/store/rsmc9kvv071g67513m76pxxqvsvc8p4n-minimap2-2.28/bin/minimap2 TMPD=/scratch/guarracino/tmp/phrs/pedcheck.$SLURM_JOB_ID; mkdir -p $TMPD
O=$1; shift
time /moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3 /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/wholecmp/scripts/runs_direct_check.py "$@" > $TMPD/out.tsv
cp $TMPD/out.tsv $O; rm -r /scratch/guarracino/tmp/phrs/pedcheck.$SLURM_JOB_ID
