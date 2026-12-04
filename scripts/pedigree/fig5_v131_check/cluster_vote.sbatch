#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J clvote
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/clvote.%A_%a.log
# usage: sbatch --array=0-3 cluster_vote.sbatch VERSION CLUSTERS_TSV OUT_DIR ; task = PAN010, PAN011, PAN027, PAN028. See cluster_vote.py.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; V=$1; CL=$2; O=$3; SMS=(PAN010 PAN011 PAN027 PAN028); SM=${SMS[$SLURM_ARRAY_TASK_ID]}
mkdir -p $O /scratch/$USER/tmp/phrs
python3 $D/corrected_release/cluster_vote.py $D $V $SM $CL 100000 /scratch/$USER/tmp/phrs/clvote.$SLURM_JOB_ID $O/$V.$SM
