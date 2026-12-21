#!/bin/bash
#SBATCH -J maskedbins
#SBATCH -p allnodes
#SBATCH -c 2
#SBATCH --mem=64G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/commonmask/logs/%x.%j.log
# Bin-level reasons for the balancing mask of mouse PHR bins (masked_bins.py).
set -euxo pipefail
date; hostname
. /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask/bin/satmask_env.sh; M=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T; C=$M/commonmask
W=/scratch/guarracino/tmp/phrs/maskedbins.${SLURM_JOB_ID}; mkdir -p $W; trap 'rm -rf $W' EXIT
for st in leptotene zygotene pachytene diplotene; do cp $M/HiC/zuo2021_$st.mcool $W/; done
py $C/bin/masked_bins.py --orig /moosefs/guarracino/HPRCv2/scripts/community/sequence_hic_correlation.py --published-dir $C/published --mcool-dir $W --sat-bed $M/satmask/mask/sat.chrom.bed --out-prefix $C/masked_bins_20000bp
date; echo done
