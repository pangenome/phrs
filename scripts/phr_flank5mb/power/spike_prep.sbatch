#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 02:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07
# R1-M8 detection power: spiked FASTA for one arm and condition (make_spike_fasta.py), bgzip + faidx, in OUT_DIR.
# usage: sbatch spike_prep.sbatch OUT_DIR ARM DONOR LENGTH IDENTITY MODE TARGETS SEED
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
O=$1; ARM=$2; DON=$3; L=$4; D=$5; MODE=$6; N=$7; SEED=$8
P=/moosefs/guarracino/HPRCv2/PHR_III; S=$P/flank5mb/power/scripts
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
SAM=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; BGZ=$(ls -d /gnu/store/*htslib-1.19*/bin/bgzip | head -1)
mkdir -p $O; echo "[$(date -Is)] host $(hostname); make_spike_fasta.py md5 $(md5sum < $S/make_spike_fasta.py | cut -c1-32)"
$PY $S/make_spike_fasta.py --fasta $P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz --samtools $SAM --keep $P/pggb_final33/keep18794.txt \
  --calls $P/flank5mb/check/out/w500final33.f773342.calls.tsv --arm $ARM --donor $DON --length $L --identity $D --mode $MODE \
  --targets $N --seed $SEED --out $O/spike
$BGZ -f -@ 2 $O/spike.mod.fa; $SAM faidx $O/spike.mod.fa.gz
[ $(wc -l < $O/spike.mod.fa.gz.fai) -eq $(wc -l < $O/spike.mod.txt) ] || { echo "ERROR fai and mod list differ"; exit 1; }
echo "[$(date -Is)] done: $(wc -l < $O/spike.mod.txt) spiked flanks, $(wc -l < $O/spike.targets.txt) targets, $(wc -l < $O/spike.queries_orig.txt) original queries"
