#!/bin/bash
#SBATCH -p allnodes
#SBATCH -x octopus02,octopus07
#SBATCH -c 12
#SBATCH -t 08:00:00
# Epstein-Barr virus (chrEBV of the GRCh38 analysis set, 171,823 bp) in all reads of one contact library: every read against the virus alone, then the reads that hit it against the whole of GRCh38 with the virus, so that human repeats cannot count as virus.
# A read holds the virus if it has an alignment on it with MAPQ 20 or more. The stretches are those of 500 bp or more whose depth is at most 1% of the mean depth of the virus.
# usage: sbatch -J NAME -o LOG virus_reads.sbatch NAME map-ont|map-hifi|sr OUT_FOLDER GRCH38.fa.gz FILE...
set -euxo pipefail
export PATH=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin:/gnu/store/0fg447ng3a9rp1xiazisipcgaxmcx3pl-pigz-2.7/bin:$PATH
N=$1; P=$2; D=$3; G=$4; shift 4; E="GRCh38#0#chrEBV"; W=/scratch/guarracino/tmp/phrs/virus.$SLURM_JOB_ID; mkdir -p $W; trap 'rm -r $W' EXIT; date; hostname; minimap2 --version; samtools --version | head -1; pigz --version; df -h /scratch | tail -1
reads() { for f in "$@"; do echo "$(date) $f $(stat -L -c %s $f) bytes" >&2; case $f in *.bam) samtools fastq -@ 4 $f;; *) pigz -dc $f;; esac; done; }
samtools faidx $G "$E" > $W/v.fa; samtools faidx $W/v.fa; cat $W/v.fa.fai
reads "$@" | minimap2 -t 8 -K 200M -ax $P --secondary=no $W/v.fa - 2> $W/mm.log | samtools view -F 4 - | cut -f1 | sort -u > $W/hits || { tail $W/mm.log; exit 1; }
wc -l < $W/hits; date
reads "$@" | python3 -c '
import itertools, sys
H = {l.rstrip(b"\n") for l in open(sys.argv[1], "rb")}; n = b = k = 0
while c := list(itertools.islice(sys.stdin.buffer, 400000)):
    s = c[1::4]; n += len(s); b += sum(map(len, s)) - len(s)
    for i in range(0, len(c), 4):
        x = c[i][1:].split()[0]
        if x in H or x.split(b"/")[0] in H: sys.stdout.buffer.writelines(c[i:i + 4]); k += 1
open(sys.argv[2], "w").write(f"{n}\t{b}\n"); print(f"{n} reads, {b} bases, {k} for the second search", file=sys.stderr)' $W/hits $W/total > $W/hits.fq
minimap2 -t 12 -ax $P --secondary=no $G $W/hits.fq 2> $W/mm2.log | samtools sort -@ 2 -o $W/all.bam -; samtools index $W/all.bam; samtools idxstats $W/all.bam | sort -k3,3nr > $W/idx; head -5 $W/idx
samtools depth -a -r "$E" -Q 20 $W/all.bam > $W/depth; samtools view -F 4 -q 20 $W/all.bam "$E" | cut -f1 | sort -u > $W/r
python3 - $N $W/total $W/r $W/depth <<'P' | tee $D/$N.tsv
import sys
name, total, r, depth = sys.argv[1:]; n, b = map(int, open(total).read().split()); v = sum(1 for _ in open(r)); d = [int(l.split("\t")[2]) for l in open(depth)]; t = .01 * sum(d) / len(d); z = []; s = 0
for i, x in enumerate(d + [float("inf")]):
    if x > t:
        if i - s >= 500: z.append(f"{s + 1}-{i}")
        s = i + 1
print("library", "reads", "bases", "virus_reads", "virus_length", "virus_mean_depth", "empty_stretches", sep="\t"); print(name, n, b, v, len(d), f"{sum(d) / len(d):.3f}", ",".join(z) or ".", sep="\t")
P
date
