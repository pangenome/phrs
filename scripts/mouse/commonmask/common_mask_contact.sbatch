#!/bin/bash
#SBATCH -J commonmask
#SBATCH -p allnodes
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 06:00:00
#SBATCH -w octopus02
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/commonmask/logs/%x.%j.log
# Common-mask mouse contact table (see common_mask_contact.py). Env and inputs as in satmask/contact.sbatch.
set -euxo pipefail
date; hostname
. /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask/bin/satmask_env.sh; M=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T; C=$M/commonmask
W=/scratch/guarracino/tmp/phrs/commonmask.${SLURM_JOB_ID}; mkdir -p $W; trap 'rm -rf $W' EXIT
for st in leptotene zygotene pachytene diplotene; do cp $M/HiC/zuo2021_$st.mcool $W/; done; ls -la $W
py $C/bin/common_mask_contact.py --orig /moosefs/guarracino/HPRCv2/scripts/community/sequence_hic_correlation.py --published-dir $C/published --mcool-dir $W --output $C/mouse_common_mask_20000bp.tsv
date; echo done
