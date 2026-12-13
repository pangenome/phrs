#!/bin/bash
# Test NVIDIA Parabricks 4.7.1-1 fq2bam (CUDA 12.9, declared for driver 570; lambda01 has driver 570.172.08 = CUDA 12.8, 4.8.0 needs CUDA 13.3 and fails) (GPU bwa-mem) against bwa 0.7.17-r1188 on CPU, 1 GPU, on lambda01, reference PAN010#1.decoy.fa.
# (1) identity: the same 400,000 Illumina pairs (SRR37825924 spots 100,000,001-100,400,000) and 400,000 Element pairs (SRR38217240
#     part_002 reads 4,000,001-4,400,000) as short_bench.sh; per primary record (name + R1/R2): contig, position, MAPQ, CIGAR, flag,
#     NM tag compared. fq2bam without duplicate marking, CPU bwa sorted the same way.
# (2) speed: 10,000,000 Illumina pairs (spots 150,000,001-160,000,000) on 1 GPU, wall time.
# bwa -K 10000000 on both sides (fixed batch size, so pairing statistics do not depend on the thread count; Parabricks asks for it
# for results compatible with bwa); fq2bam needs a PU field in the read group. usage: bash pb_test.sh GPU_INDEX
set -euxo pipefail
G=$1; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; export REF_PATH=/nonexistent/%s
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; B=$HOME/.guix-profile/bin/bwa; F=/gnu/store/sjzg68akxlirqmm9vmmhrfvxnvdx7fa7-sra-tools-2.10.6/bin/fastq-dump
R=$D/illumina/ref/PAN010#1.decoy.fa; W=$(mktemp -d /scratch/$USER/tmp/phrs/pbtest.XXXX); C=$D/containers/parabricks_4.7.1-1.sif
export APPTAINER_CACHEDIR=/scratch/$USER/tmp/phrs/tools/cache APPTAINER_TMPDIR=/scratch/$USER/tmp/phrs/tools/tmp
log () { echo "[$(date -Is)] $*"; }; log "start, GPU $G: $(nvidia-smi --query-gpu=name,memory.used,utilization.gpu --format=csv,noheader -i $G)"
[ -s $C ] || { apptainer pull $C.part docker://nvcr.io/nvidia/clara/clara-parabricks@sha256:191f3e113631493888c9a54534f6484614f645f6767cb0078c4f1b8ac116a34b; mv $C.part $C; }
PB="apptainer exec --nv -B /moosefs,/scratch,/mnt/nvme3n1 $C pbrun"; $PB version
$F -Z --split-spot -N 100000001 -X 100400000 short/sra/SRR37825924.sra 2> /dev/null | awk -v a=$W/ill_1.fq -v b=$W/ill_2.fq '{if (int((NR - 1) / 4) % 2 == 0) print > a; else print > b}'
python3 -c 'import gzip, itertools, sys; sys.stdout.writelines(itertools.islice(gzip.open(sys.argv[1], "rt"), 16000000, 17600000))' short/element/SRR38217240/6803_R1.part_002.fastq.gz > $W/el_1.fq; python3 -c 'import gzip, itertools, sys; sys.stdout.writelines(itertools.islice(gzip.open(sys.argv[1], "rt"), 16000000, 17600000))' short/element/SRR38217240/6803_R2.part_002.fastq.gz > $W/el_2.fq
for k in ill el; do
  log "$k: $(($(wc -l < $W/${k}_1.fq) / 4)) pairs"
  taskset -c 0-15 $B mem -t 16 -K 10000000 -R "@RG\tID:$k\tLB:$k\tPL:ILLUMINA\tSM:PAN010\tPU:$k" $R $W/${k}_1.fq $W/${k}_2.fq 2> $W/$k.bwa.log | $S sort -@ 4 -o $W/$k.cpu.bam -
  s=$(date +%s); CUDA_VISIBLE_DEVICES=$G $PB fq2bam --ref $R --in-fq $W/${k}_1.fq $W/${k}_2.fq "@RG\tID:$k\tLB:$k\tPL:ILLUMINA\tSM:PAN010\tPU:$k" --bwa-options="-K 10000000" --out-bam $W/$k.gpu.bam --num-gpus 1 --no-markdups --tmp-dir $W > $W/$k.pb.log 2>&1 || { tail -30 $W/$k.pb.log; exit 1; }
  log "$k fq2bam wall $(( $(date +%s) - s )) s"
  for v in cpu gpu; do $S view -F 0x900 $W/$k.$v.bam | awk -v OFS='\t' '{nm = "NA"; for (i = 12; i <= NF; i++) if ($i ~ /^NM:i:/) nm = substr($i, 6); print $1 "/" (and($2, 64) ? 1 : 2), $2, $3, $4, $5, $6, nm}' | sort > $W/$k.$v.tsv; done
  join -t $'\t' $W/$k.cpu.tsv $W/$k.gpu.tsv | awk -F'\t' -v k=$k '{n++; if ($2 == $8 && $3 == $9 && $4 == $10 && $5 == $11 && $6 == $12 && $7 == $13) s++; else {d++; if ($3 != $9 || $4 != $10) dp++; if ($5 != $11) dq++; if ($6 != $12) dc++}} END {printf "%s: %d records compared, identical %d, differ %d (position %d, MAPQ %d, CIGAR %d)\n", k, n, s, d, dp, dq, dc}'
  echo "$k records cpu $(wc -l < $W/$k.cpu.tsv) gpu $(wc -l < $W/$k.gpu.tsv)"
  join -t $'\t' $W/$k.cpu.tsv $W/$k.gpu.tsv | awk -F'\t' '$2 != $8 || $3 != $9 || $4 != $10 || $5 != $11 || $6 != $12 || $7 != $13' | head -5
done
$F -Z --split-spot -N 150000001 -X 160000000 short/sra/SRR37825924.sra 2> /dev/null | awk -v a=$W/big_1.fq -v b=$W/big_2.fq '{if (int((NR - 1) / 4) % 2 == 0) print > a; else print > b}'
s=$(date +%s); CUDA_VISIBLE_DEVICES=$G $PB fq2bam --ref $R --in-fq $W/big_1.fq $W/big_2.fq "@RG\tID:big\tLB:big\tPL:ILLUMINA\tSM:PAN010\tPU:big" --bwa-options="-K 10000000" --out-bam $W/big.gpu.bam --num-gpus 1 --tmp-dir $W > $W/big.pb.log 2>&1 || { tail -30 $W/big.pb.log; exit 1; }
e=$(( $(date +%s) - s )); log "speed: 10,000,000 pairs on 1 GPU in $e s = $(( 10000000 / e )) pairs/s (CPU bwa at 64 threads: 14,200 pairs/s)"
grep -i -E "time|GPU" $W/big.pb.log | tail -5; rm -r $W; log DONE
