#!/bin/bash
#SBATCH -J internal_telomeres
#SBATCH -p allnodes
#SBATCH -x octopus02
#SBATCH -c 24
#SBATCH -t 04:00:00
# internal_telomeres.py on all assemblies (*.fa.gz of a folder), 12 at a time, one table
# usage: sbatch -o LOG internal_telomeres.sbatch SCRIPT_FOLDER ASSEMBLY_FOLDER OUT_TSV
set -euxo pipefail
export PATH=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin:$PATH S=$1; W=/scratch/guarracino/tmp/phrs/inttel.$SLURM_JOB_ID; export W; mkdir -p $W; trap 'rm -r $W' EXIT; date; hostname; command -v python3 bgzip
one() { set -euo pipefail; n=$(basename $1 .fa.gz); bgzip -dc -@ 1 $1 | python3 -B $S/internal_telomeres.py $n > $W/$n.out; echo "$(date +%T) $(tail -1 $W/$n.out)"; }; export -f one
ls $2/*.fa.gz | xargs -P 12 -I{} bash -c 'one {}'; [ $(cat $W/*.out | grep -c '^TOTAL') -eq $(ls $2/*.fa.gz | wc -l) ]
cat $W/*.out > $3; echo "$(grep -c '^TOTAL' $3) assemblies, $(grep -c '^ARRAY' $3) arrays next to a run of Ns"; date
