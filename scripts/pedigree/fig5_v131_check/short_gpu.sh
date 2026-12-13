#!/bin/bash
# Short reads of one person and one source to BOTH released v1.3.1 haplotypes, all-to-one (HG002 Q100), on 2 GPUs of lambda01:
# NVIDIA Parabricks 4.7.1-1 fq2bam = GPU bwa mem 0.7.17 (pb_test.sh: 800,000 of 800,000 records identical to CPU bwa for Illumina
# and Element, with -K 10000000 on both), coordinate sort, duplicate marking (Parabricks, Picard MarkDuplicates logic; the CPU
# short_map.sh used samtools fixmate -m + markdup -s), CRAM. One fq2bam per haplotype, both in parallel on the same local input:
# Illumina .sra -> fasterq-dump --split-3 to /scratch once; Element .fastq.gz copied to /scratch once. Read group per input set:
# ID = PU = run (Illumina) or run.part (Element), LB = source, SM = person. CPU work pinned to cores 64-95,192-255 (96 cores, user 2026-12-06: each fq2bam uses ~27 cores, 3 GPUs ~81).
# usage: bash short_gpu.sh SM SOURCE GPU_HAP1 GPU_HAP2 [RESUME_DIR]   (same GPU twice: the two haplotypes run one after the other on it;
# RESUME_DIR = scratch dir of a killed job: reuse its input and skip each haplotype with hH.done, written after a complete fq2bam)
# Host memory: each fq2bam starts only when MemAvailable >= 250 GB (3 fq2bam were OOM-killed on 2026-12-06 while another user's
# process held 333 GB). The kills were caused by fq2bam itself: its sort/postsort (duplicate marking) phase defaults to
# --memory-limit = half the RAM (503 GB) and reached 183 + 179 GB for 414 M pairs; now --memory-limit 80 per fq2bam.
# RSS of my Parabricks processes (pb*, postsort, sort) and MemAvailable are logged every 60 s to SCRATCH/mem.log.
# The GPU part ends after fq2bam; short_post.sh (in background, so the GPUs take the next job) writes the outputs:
# illumina/cram/SM#H.SOURCE.cram (+crai) and .flagstat.txt .dupmetrics.txt .mapq.txt .stats_summary.txt, H = 1 and 2
set -euxo pipefail
I=${ILL:-illumina}; A=${ASM:-norm_v131}; LP=${LOGP:-}; CC=${CPUSET:-64-95,192-255}  # v1.3.2 re-alignment: ILL=illumina_v132 ASM=v132_work/norm LOGP=v132. CPUSET=96-191
HS=${HAPS:-1 2}  # HAPS=2: only haplotype 2 (2026-12-09, PAN028#2 with the reassembly pieces); short_post.sh reads HAPS too
export REF_PATH=/nonexistent/%s
SM=$1; SRC=$2; G1=$3; G2=$4; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; FQ=/gnu/store/sjzg68akxlirqmm9vmmhrfvxnvdx7fa7-sra-tools-2.10.6/bin/fasterq-dump
C=$D/containers/parabricks_4.7.1-1.sif; PL=$([ $SRC = element_cell ] && echo ELEMENT || echo ILLUMINA)
for H in $HS; do [ -e $I/cram/$SM#$H.$SRC.cram ] && { echo "ERROR $I/cram/$SM#$H.$SRC.cram exists"; exit 1; }; [ -s $I/ref/$SM#$H.decoy.fa.sa ] || { echo "ERROR no bwa index $SM#$H"; exit 1; }; done
log () { echo "[$(date -Is)] $*"; }
memok () { while [ $(awk '/MemAvailable/ {print int($2 / 1048576)}' /proc/meminfo) -lt 250 ]; do log "MemAvailable $(awk '/MemAvailable/ {print int($2 / 1048576)}' /proc/meminfo) GB < 250, waiting"; sleep 60; done; }
if [ $# -eq 5 ]; then W=$5; [ -s $W/in_fq.list ] || { echo "ERROR no $W/in_fq.list to resume"; exit 1; }; else W=$(mktemp -d /scratch/$USER/tmp/phrs/shortgpu.$SM.$SRC.XXXX); fi
log "start $SM $SRC on $(hostname), GPUs $G1 (hap 1) $G2 (hap 2), scratch $W ($(df -h --output=avail /scratch | tail -1) free)"
nvidia-smi --query-gpu=index,memory.used,utilization.gpu --format=csv,noheader -i $(echo $G1 $G2 | tr ' ' '\n' | sort -u | paste -sd,)
for g in $(echo $G1 $G2 | tr " " "\n" | sort -u); do [ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i $g) -ge 42000 ] || { echo "ERROR GPU $g has < 42,000 MiB free (fq2bam used ~38,300)"; exit 1; }; done
L=$W/in_fq.list
[ $# -eq 5 ] && log "resume $W, input kept: $(cat $L | cut -d' ' -f1,2 | tr '\n' ' ')" || { : > $L
while IFS=$'\t' read -r run sm src; do
  [ "$sm" = "$SM" ] && [ "$src" = "$SRC" ] || continue
  if [ $SRC = element_cell ]; then
    for r1 in short/element/$run/*_R1.part_*.fastq.gz; do
      r2=${r1/_R1./_R2.}; [ -s $r2 ] || { echo "ERROR no mate file $r2"; exit 1; }; p=$run.$(basename $r1 .fastq.gz | sed 's/.*_R1\.//')
      log "copy $r1 $r2"; cp $r1 $W/$p.R1.fastq.gz; cp $r2 $W/$p.R2.fastq.gz
      echo "$W/$p.R1.fastq.gz $W/$p.R2.fastq.gz @RG\tID:$p\tLB:$SRC\tPL:$PL\tSM:$SM\tPU:$p" >> $L; done
  else
    log "fasterq-dump $run"; taskset -c $CC $FQ --split-3 -e 16 -t $W/fqtmp -O $W short/sra/$run.sra
    [ ! -e $W/$run.sra.fastq ] || { echo "ERROR $run has unpaired reads in $W/$run.sra.fastq"; exit 1; }  # fasterq-dump names outputs after the .sra file
    [ -s $W/$run.sra_1.fastq ] && [ -s $W/$run.sra_2.fastq ] || { echo "ERROR no $W/$run.sra_1.fastq or _2"; exit 1; }; log "$run dumped (counts in the fasterq-dump lines above)"
    echo "$W/$run.sra_1.fastq $W/$run.sra_2.fastq @RG\tID:$run\tLB:$SRC\tPL:$PL\tSM:$SM\tPU:$run" >> $L
  fi
done < scripts_tmp/short_runs_all.tsv; }
[ -s $L ] || { echo "ERROR no run for $SM $SRC"; exit 1; }; cat $L; log "input ready: $(du -sh $W | cut -f1)"
( while true; do echo "$(date -Is) MemAvailable_GB $(awk '/MemAvailable/ {print int($2 / 1048576)}' /proc/meminfo) my_pb_RSS_GB $(ps -u $USER -o rss=,comm= | awk '$2 ~ /^(pb|postsort|sort)/ {s += $1} END {print int(s / 1048576)}')" >> $W/mem.log; sleep 60; done ) & MEMLOG=$!
for H in $HS; do
  [ -e $W/h$H.done ] && { log "hap $H already done in $W, skipped"; continue; }
  G=$([ $H = 1 ] && echo $G1 || echo $G2); mkdir -p $W/tmp$H; memok
  ( s=$(date +%s); CUDA_VISIBLE_DEVICES=$G taskset -c $CC apptainer exec --nv -B /moosefs,/scratch,/mnt/nvme3n1 $C pbrun fq2bam --ref $D/$I/ref/$SM#$H.decoy.fa \
      --in-fq-list $L --bwa-options="-K 10000000" --memory-limit 80 --out-bam $W/h$H.cram --out-duplicate-metrics $W/h$H.dupmetrics.txt --num-gpus 1 --tmp-dir $W/tmp$H > $W/h$H.pb.log 2>&1 \
      || { tail -30 $W/h$H.pb.log; tail -5 $W/mem.log; exit 1; }; touch $W/h$H.done; log "hap $H fq2bam wall $(( $(date +%s) - s )) s" ) &
  [ $G1 != $G2 ] || { wait $! || { echo "ERROR fq2bam hap $H"; kill $MEMLOG; exit 1; }; }  # one GPU: haplotypes one after the other
done
if [ $G1 != $G2 ]; then for k in $(jobs -p | grep -v -x $MEMLOG); do wait $k || { echo "ERROR fq2bam"; kill $MEMLOG; exit 1; }; done; fi
kill $MEMLOG; log "memory: max my_pb_RSS_GB $(awk '{print $5}' $W/mem.log | sort -n | tail -1), min MemAvailable_GB $(awk '{print $3}' $W/mem.log | sort -n | head -1)"
for H in $HS; do grep -E "Total Time|ERROR" $W/h$H.pb.log | tail -3; done; rm -f $W/*.fastq $W/*.fastq.gz
nohup bash scripts_tmp/short_post.sh $SM $SRC $W > logs/${LP}shortpost.$SM.$SRC.log 2>&1 < /dev/null &
log "GPU part DONE $SM $SRC, post-processing in background (pid $!, logs/${LP}shortpost.$SM.$SRC.log)"
