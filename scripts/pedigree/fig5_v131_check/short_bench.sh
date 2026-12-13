#!/bin/bash
# bwa mem 0.7.17 speed on lambda01 for the time estimate: 400,000 Illumina pairs (SRR37825924, spots from 40% of the run) and
# 400,000 Element pairs (SRR38217240 part_002, reads 4,000,001-4,400,000) against PAN010#1.decoy.fa, -t 64, wall time of bwa only.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; B=$HOME/.guix-profile/bin/bwa; F=/gnu/store/sjzg68akxlirqmm9vmmhrfvxnvdx7fa7-sra-tools-2.10.6/bin/fastq-dump
W=$(mktemp -d /scratch/$USER/tmp/phrs/bench.XXXX); R=illumina/ref/PAN010#1.decoy.fa
$F -Z --split-spot -N 100000001 -X 100400000 short/sra/SRR37825924.sra > $W/ill.fq 2> /dev/null
zcat short/element/SRR38217240/6803_R1.part_002.fastq.gz | sed -n '16000001,17600000p' > $W/e1.fq; zcat short/element/SRR38217240/6803_R2.part_002.fastq.gz | sed -n '16000001,17600000p' > $W/e2.fq
echo "illumina reads $(($(wc -l < $W/ill.fq) / 4)), element pairs $(($(wc -l < $W/e1.fq) / 4))"
cat $R.sa > /dev/null; cat $R.bwt > /dev/null
s=$(date +%s); taskset -c 192-255 $B mem -p -t 64 $R $W/ill.fq 2> $W/ill.log > /dev/null; e=$(date +%s); echo "illumina 400k pairs: $((e - s)) s"
s=$(date +%s); taskset -c 192-255 $B mem -t 64 $R $W/e1.fq $W/e2.fq 2> $W/el.log > /dev/null; e=$(date +%s); echo "element 400k pairs: $((e - s)) s"
grep "Real time" $W/ill.log $W/el.log; rm -r $W
echo "element R1 part sizes (bytes): $(stat -c %s short/element/*/*_R1.part_*.fastq.gz | tr '\n' ' ')"
