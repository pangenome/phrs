#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 2
#SBATCH --mem=48G
#SBATCH -t 2:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J clkmer
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/clkmer.%A_%a.log
# usage: sbatch --array=0-3 cluster_kmers.sbatch VERSION CLUSTERS_TSV OUT_DIR ; see cluster_kmers.py
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; SMS=(PAN010 PAN011 PAN027 PAN028); SM=${SMS[$SLURM_ARRAY_TASK_ID]}; mkdir -p $3 /scratch/$USER/tmp/phrs
python3 $D/corrected_release/cluster_kmers.py $D $1 $SM $2 /scratch/$USER/tmp/phrs/clkmer.$SLURM_JOB_ID $3/kmers.$1.$SM.tsv
