#!/bin/bash
# Apply the accepted reassembly pieces of one haplotype (apply_reasm.py) to its v1.3.2 full build, then Merqury on the person
# (other haplotype unchanged from v132_work/full). usage: reasm_apply_qv.sh HAP CORES   out: v132_work/reasm_applied/HAP.fa, merqury/v132reasm/SM
set -euxo pipefail
H=$1; C=$2; SM=${H%#*}; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D
ST=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; BG=$(dirname $ST)/bgzip; [ -x $BG ] || BG=$(ls /gnu/store/*htslib*/bin/bgzip | head -1)
log(){ echo "[$(date -Is)] $*"; }
mkdir -p v132_work/reasm_applied v132_work/qv_in/reasm
taskset -c $C python3 scripts_tmp/apply_reasm.py $H v132_work/reasm_applied/$H.fa
$ST faidx v132_work/reasm_applied/$H.fa
paste <(cut -f1,2 v132_work/full/$H.fa.fai) <(cut -f2 v132_work/reasm_applied/$H.fa.fai) | awk '$2 != $3 {print "length change", $1, $2, "->", $3}'
for h in 1 2; do
  f=v132_work/full/$SM#$h.fa; [ "$SM#$h" = "$H" ] && f=v132_work/reasm_applied/$H.fa
  taskset -c $C $BG -@ 8 -c $f > v132_work/qv_in/reasm/$SM#$h.fa.gz
done
log "Merqury $SM"
SLURM_CPUS_PER_TASK=8 taskset -c $C bash scripts_tmp/merqury_run.sbatch $D $SM v132_work/qv_in/reasm v132reasm
cat merqury/v132reasm/$SM/$SM.qv; log DONE
