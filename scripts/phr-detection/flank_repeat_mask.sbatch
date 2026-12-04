#!/bin/bash
#SBATCH -J flankmask
#SBATCH -p allnodes
#SBATCH --exclude=octopus05,octopus06,octopus07
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH -t 04:00:00
# Repeat mask of all 500 kb flanks (flank_repeat_mask.py per haplotype), concatenated and sorted into OUT.
# usage: sbatch flank_repeat_mask.sbatch FAI RM_DIR SCRIPT_DIR OUT_TSV_GZ
set -euxo pipefail
FAI=$1; RM=$2; SD=$3; OUT=$4
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
W=/scratch/guarracino/tmp/phrs/flankmask.$SLURM_JOB_ID; mkdir -p $W; trap 'rm -rf $W' EXIT
echo "[$(date -Is)] start host $(hostname) FAI $FAI RM $RM OUT $OUT"
cut -f1 $FAI | cut -d'#' -f1-2 | sort -u > $W/haps.txt
echo "[$(date -Is)] haplotypes $(wc -l < $W/haps.txt)"
while read -r h; do s=${h%%#*}; n=${h##*#}
  if [ "$s" = CHM13 ]; then f=$RM/chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed.gz; else f=$RM/${s}_hap${n}.RepeatMasker.bed.gz; fi
  [ -s "$f" ] || { echo "FATAL missing $f"; exit 1; }
  echo "$h $f"
done < $W/haps.txt > $W/jobs.txt
xargs -P 16 -L 1 sh -c "$PY $SD/flank_repeat_mask.py $FAI \"\$0\" \"\$1\" $W/\$(echo \"\$0\" | tr '#' _).tsv 2>> $W/\$(echo \"\$0\" | tr '#' _).log" < $W/jobs.txt
cat $W/*.log
n=$(ls $W/*.tsv | wc -l); [ "$n" -eq "$(wc -l < $W/haps.txt)" ] || { echo "FATAL $n tsv for $(wc -l < $W/haps.txt) haplotypes"; exit 1; }
cat $W/*.tsv | sort -k1,1 -k2,2n -S 8G | gzip > $W/out.tsv.gz
echo "[$(date -Is)] rows $(zcat $W/out.tsv.gz | wc -l), flanks $(zcat $W/out.tsv.gz | cut -f1 | uniq | wc -l) of $(wc -l < $FAI)"
zcat $W/out.tsv.gz | awk -F'\t' '{b[$4]+=$3-$2} END{for(k in b) print "bp", k, b[k]}'
cp $W/out.tsv.gz $OUT
echo "[$(date -Is)] done $OUT"
