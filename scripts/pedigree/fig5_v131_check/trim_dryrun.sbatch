#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 2
#SBATCH --mem=32G
#SBATCH -t 2:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J trimdry
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/trimdry.%A_%a.log
# usage: sbatch --array=0-3 trim_dryrun.sbatch OUT_DIR ; round 1 pieces (gap rule keep list of g1/rebuild_v131) of each person, v131
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; SMS=(PAN010 PAN011 PAN027 PAN028); SM=${SMS[$SLURM_ARRAY_TASK_ID]}; mkdir -p $1 /scratch/$USER/tmp/phrs
python3 scripts_tmp/trim_dryrun.py norm_v131 $SM g1/apply_v131/$SM/runs ex:5000 more g1/rebuild_v131/$SM/gap100k.keep.txt scripts_tmp/wfa2-49c255d/wfa2_global $1/$SM.trim.tsv
