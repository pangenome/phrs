#!/bin/bash
# Extended Data Fig. 4 inputs: the six telomere-first 60 kb ends (q ends reverse-complemented), FASTA on stdout.
# usage: ssh octopus01 bash -s [-- VERSION RELEASED_DIR FINALS_TSV] < ed4_windows.sh > data/ed4_pairwise_windows.fa
#   (defaults v11 norm_v11 scripts_tmp/g1_finals.tsv); then FastGA -T8 -f8192 -s200 -c70 -i0.6 -pafx w.fa w.fa > data/ed4_pairwise.paf
#   (FAtoGDB and GIXmake in PATH) and ed4_pairwise_dotplot.py data/ed4_pairwise_windows.fa data/ed4_pairwise.paf 21149 41149 OUT
set -euo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
V=${1:-v11}; REL=${2:-norm_v11}; FT=${3:-scripts_tmp/g1_finals.tsv}
FTC=$(cat $FT)  # read once: FT may be a pipe, e.g. <(printf ...)
fin () { awk -F'\t' -v s=$1 -v v=$V '$1 == v && $2 == s {print $3}' <<< "$FTC"; }
SELF=$(fin PAN027); DAD=$(fin PAN011); [ -n "$SELF" ] && [ -n "$DAD" ] || { echo "ERROR no $V rows for PAN027/PAN011 in $FT" >&2; exit 1; }
echo "finals $FT version $V, released $REL" >&2
w () { local L; L=$(awk -v c="$2" '$1 == c {print $2}' "$1.fai"); $S faidx -i "$1" "$2:$((L - 59999))-$L" | sed "1s/.*/>$3/"; echo "$3 $1 $2 length $L" >&2; }
w $SELF/PAN027#2.fa.gz 'PAN027#2#chr9' SELF.p.chr9q
w $REL/PAN011#2.fa.gz 'PAN011#2#chr9' DAD.h2.chr9q.released
w $DAD/PAN011#2.fa.gz 'PAN011#2#chr9' DAD.h2.chr9q.corrected
w $DAD/PAN011#2.fa.gz 'PAN011#2#chr3' DAD.h2.chr3q
w $DAD/PAN011#1.fa.gz 'PAN011#1#chr3' DAD.h1.chr3q
w $DAD/PAN011#1.fa.gz 'PAN011#1#chr9' DAD.h1.chr9q
