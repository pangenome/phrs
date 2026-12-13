#!/bin/bash
# v1.3.2 full build of one person after its long-read DeepVariant: long checks, full apply, Merqury (v132full).
# usage: full_chain.sh SM CORES   (lambda01; logs/full_chain.SM.log)
set -euxo pipefail
SM=$1; C=$2; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D
ST=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; BC=/gnu/store/2vhd0r98x47gy8fcn4dnq7vq9ybnmm4w-bcftools-1.21/bin/bcftools; BG=$(ls /gnu/store/*htslib*/bin/bgzip | head -1)
for h in $SM#1 $SM#2; do
  echo "[$(date -Is)] $h long checks"
  taskset -c $C python3 scripts_tmp/edit_longdv.py $h $BC v132_work/longdv/$h.tsv > v132_work/longdv/$h.summary.tsv 2> logs/edit_longdv.$h.log
  taskset -c $C python3 scripts_tmp/long_only.py $h $BC v132_work/long_only/$h > logs/long_only.$h.log 2>&1
  taskset -c $C python3 scripts_tmp/edit_kmers.py $h v132_work/long_only/$h.vcf.gz v132_work/short/$h.v131.own.fa v132_work/long_only/$h.kmers > /dev/null 2> logs/long_only_kmers.$h.log
  echo "[$(date -Is)] $h full apply"
  taskset -c $C python3 scripts_tmp/apply_edits.py $h $ST $BC $BG v132_work/full full
  /usr/bin/bgzip -@ 8 -c v132_work/full/$h.fa > v132_work/qv_in/full/$h.fa.gz
done
echo "[$(date -Is)] $SM Merqury v132full"
SLURM_CPUS_PER_TASK=8 taskset -c $C bash scripts_tmp/merqury_run.sbatch $D $SM v132_work/qv_in/full v132full > logs/qv_v132.$SM.full.log 2>&1
echo "[$(date -Is)] DONE $SM"
