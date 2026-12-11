#!/bin/bash
#SBATCH -J kall_parts
#SBATCH -p allnodes
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 01:30:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/logs/%x.%A_%a.log
# Targets of the all-vs-all mash call: part i of P = flanks on lines i, i+P, ... of the 500 kb .fai (all 18,827), cut into 5 kb windows
# (kmer_windows.py), mash sketch k 21 s 1000 -> kmer/kall/parts/part_i.msh (+ .names, .nwin).
# Set version (2026-12-09): flanks from FAI (env, default the 18,827 .fai), parts written to PARTS (env, default kall/parts).
# usage: FAI=... PARTS=... sbatch --export=ALL --array=1-P kmerall_parts_set.sbatch P
set -euxo pipefail
P=$1; i=$SLURM_ARRAY_TASK_ID; D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer; O=${PARTS:-$D/kall/parts}; mkdir -p $O; FAI=${FAI:-/moosefs/guarracino/HPRCv2/PHR_III/hprcv2.1Mb.telo_500kb_trimmed.fa.gz.fai}; echo "FAI $FAI PARTS $O"
F=/moosefs/guarracino/HPRCv2/PHR_III/hprcv2.1Mb.telo_500kb_trimmed.fa.gz
export PATH=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin:/gnu/store/zpvpvr4lmqlsb07lcapwjjh4ybp1cba6-mash-2.1/bin:$PATH
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
W0=/scratch/$USER/tmp/phrs/kall_parts.$SLURM_ARRAY_JOB_ID.$i; mkdir -p $W0; trap 'rm -rf $W0' EXIT
date; hostname; echo "part $i of $P"
awk -v i=$i -v p=$P '(NR - i) % p == 0 {print $1}' $FAI > $O/part_$i.names; wc -l < $O/part_$i.names
$PY $D/scripts/kmer_windows.py $F $O/part_$i.names 5000 $W0/t.fa
mash sketch -k 21 -s 1000 -i -p 8 -o $W0/part $W0/t.fa
grep -c '>' $W0/t.fa > $O/part_$i.nwin; cp $W0/part.msh $O/part_$i.msh.part; mv $O/part_$i.msh.part $O/part_$i.msh; ls -la $O/part_$i.*; date
