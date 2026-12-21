#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH -t 4:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07
# Records longer than 2.1 Mb from a query chromosome to the same chromosome of the parent (the transmitted-copy chains of whole-chromosome
# alignments), in the raw PAF and in each filtered PAF present (N=18 and the N scan). out: wholecmp/long_same_chrom.tsv
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
V=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132; C=$V/wholecmp; O=$C/long_same_chrom.tsv; printf "transmission\tfilter\trecords_over_2.1Mb_same_chrom\tbp\n" > $O.part
count () { /usr/bin/pigz -dc -p 4 $1 | awk -F'\t' '{q=$1; sub(/.*#/,"",q); t=$6; sub(/.*[#_]/,"",t); if (q == t && $11 > 2100000) {n++; b += $4 - $3}} END {printf "%d\t%.0f\n", n, b}'; }
for t in pat:PAN027pat_vs_PAN011_joint:8 mat:PAN027mat_vs_PAN010_joint:4 kid:PAN028mat_vs_PAN027_joint:8; do IFS=: read -r T CID K <<< "$t"
  printf "$T\traw\t%s\n" "$(count $V/whole_$T/raw_paf/$CID.frequency32.piece300000000.batches$K.paf.gz)" >> $O.part
  printf "$T\t18\t%s\n" "$(count $C/chm13/n18/$T/filtered_paf/$CID.18to18.paf.gz)" >> $O.part
  for n in 20 22 24 26 28 30 32 40 48 56 64; do f=$C/scoring/ani_n${n}_whole/chm13/n18/$T/filtered_paf/$CID.${n}to${n}.paf.gz
    if [ -s $f ]; then printf "$T\t$n\t%s\n" "$(count $f)" >> $O.part; else echo "not ready: $f"; fi; done; done
mv $O.part $O; cat $O
