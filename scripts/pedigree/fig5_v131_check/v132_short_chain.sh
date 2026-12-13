#!/bin/bash
# v1.3.2 step 6: after v132_refs.sh ends ALL DONE, re-align the 12 short-read sets (4 persons x Element/Illumina cell/blood Illumina) to the
# v1.3.2 haplotypes (short_gpu_queue.sh, 2 workers: GPU 1 and GPU 3, one haplotype after the other; GPU 0 is used by another user since 2026-12-09; CPU 96-191) and then call Parabricks DeepVariant on the 24 CRAMs
# (pb_dv_queue.sh on GPUs 0, 1, 3). usage: bash v132_short_chain.sh   (lambda01; log logs/v132.short_chain.log)
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; export ILL=illumina_v132 ASM=v132_work/norm LOGP=v132. CPUSET=96-191
until grep -q "ALL DONE" logs/v132.refs.log; do grep -q "ERROR" <(grep -v "^+" logs/v132.refs.log) && { echo "ERROR refs failed"; exit 1; }; sleep 120; done
cp scripts_tmp/short_gpu_queue_1.txt scripts_tmp/v132_gpu_queue.txt; : > scripts_tmp/v132_gpu_queue.txt.claimed
bash scripts_tmp/short_gpu_queue.sh scripts_tmp/v132_gpu_queue.txt 1 1 > logs/v132.gpuq.1.log 2>&1 & a=$!
sleep 600; bash scripts_tmp/short_gpu_queue.sh scripts_tmp/v132_gpu_queue.txt 3 3 > logs/v132.gpuq.3.log 2>&1 & b=$!
wait $a; wait $b
for s in PAN010 PAN011 PAN027 PAN028; do for src in element_cell illumina_cell illumina_blood; do for h in 1 2; do
  until [ -s illumina_v132/cram/$s#$h.$src.cram.crai ]; do grep -q -E "ERROR" <(grep -v "^+" logs/v132.shortpost.$s.$src.log) && { echo "ERROR post $s $src"; exit 1; }; sleep 120; done
  echo "$s $h $src"; done; done; done > scripts_tmp/v132_dv_queue.txt
: > scripts_tmp/v132_dv_queue.txt.claimed
bash scripts_tmp/pb_dv_queue.sh scripts_tmp/v132_dv_queue.txt 0 96-127 > logs/v132.dvq.0.log 2>&1 & a=$!
bash scripts_tmp/pb_dv_queue.sh scripts_tmp/v132_dv_queue.txt 1 128-159 > logs/v132.dvq.1.log 2>&1 & b=$!
bash scripts_tmp/pb_dv_queue.sh scripts_tmp/v132_dv_queue.txt 3 160-191 > logs/v132.dvq.3.log 2>&1 & c=$!
wait $a; wait $b; wait $c; echo "[$(date -Is)] ALL DONE"
