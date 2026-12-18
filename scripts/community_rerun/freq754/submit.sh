#!/bin/bash
# Partition files in paper arm naming (current = paper March file, identical partition to the final33 file; freq754 = 754-seed partition) and the two runs.
set -euxo pipefail
F33=/moosefs/guarracino/HPRCv2/PHR_III/pggb_final33; W=$F33/freq754; mkdir -p $W/logs
CUR=/moosefs/guarracino/HPRCv2/PHR_III/similarity/hprcv2.1Mb.subtelo.arm-leiden.communities.tsv
[ -e $W/arm.communities.freq754.paper_names.tsv ] && { echo "ERROR exists"; exit 1; }
awk -F'\t' 'BEGIN{OFS="\t"} NR==1{print; next} {c=$2; if($1=="chr7_parm"||$1=="chr9_qarm"||$1=="chr16_qarm") c="C8"; else if($1=="chr15_qarm") c="C3"; print $1,c}' $CUR > $W/arm.communities.freq754.paper_names.tsv
# must equal the freq754 file written in final33 naming
diff <(tail -n +2 $W/arm.communities.freq754.paper_names.tsv | sed 's/arm\t/\t/' | sort) <(tail -n +2 $F33/communities/arm.arm-leiden.communities.freq754.tsv | sort)
cp $(dirname $0)/contact_comm.sbatch $W/contact_comm.sbatch
cd $W
sbatch --parsable -J ccomm_reg -o $W/logs/ccomm_reg.%j.log contact_comm.sbatch $CUR $W/reg
sbatch --parsable -J ccomm_f754 -o $W/logs/ccomm_f754.%j.log contact_comm.sbatch $W/arm.communities.freq754.paper_names.tsv $W/f754
