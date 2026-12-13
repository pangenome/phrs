#!/bin/bash
# Trial of reassembly pieces not yet in accepted.tsv (user 2026-12-09: a region passing all rules is applied in a separate file, Merqury,
# removed if QV drops): apply_reasm.py with ACCEPTED=LIST on HAP -> v132_work/reasm_trial/HAP.fa, Merqury with the other haplotype from
# v132_work/full (tag v132trial); compare with merqury/v132full. usage: reasm_trial_qv.sh HAP LIST CORES
set -euxo pipefail
H=$1; LST=$2; C=$3; SM=${H%#*}; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; BG=/gnu/store/0p13ydr7lj09jvcc7z159nyhpv1mly6g-htslib-1.14/bin/bgzip
mkdir -p v132_work/reasm_trial v132_work/qv_in/trial
ACCEPTED=$LST taskset -c $C python3 scripts_tmp/apply_reasm.py $H v132_work/reasm_trial/$H.fa; $S faidx v132_work/reasm_trial/$H.fa
paste <(cut -f1,2 v132_work/full/$H.fa.fai) <(cut -f2 v132_work/reasm_trial/$H.fa.fai) | awk '$2 != $3 {print "length change", $1, $2, "->", $3}'
for h in 1 2; do f=v132_work/full/$SM#$h.fa; [ "$SM#$h" = "$H" ] && f=v132_work/reasm_trial/$H.fa; taskset -c $C $BG -@ 8 -c $f > v132_work/qv_in/trial/$SM#$h.fa.gz; done
SLURM_CPUS_PER_TASK=8 taskset -c $C bash scripts_tmp/merqury_run.sbatch $D $SM v132_work/qv_in/trial v132trial
echo "v132full:"; cat merqury/v132full/$SM/$SM.qv; echo "trial:"; cat merqury/v132trial/$SM/$SM.qv; echo "[$(date -Is)] DONE"
