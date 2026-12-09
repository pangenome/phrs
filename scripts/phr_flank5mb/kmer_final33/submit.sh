#!/bin/bash
# Alignment-free (mash) all-vs-all PHR call on the final set (18,794 flanks), same rule and code as kmer/kall/run (2925033), targets rebuilt without the 33 excluded flanks.
set -euxo pipefail
K=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer; O=$K/kfinal33; B=/moosefs/guarracino/HPRCv2/PHR_III
PAPER=$B/flank5mb/check/out/w500final33.f773342.calls.tsv
mkdir -p $O/parts
[ -e $O/flanks.fai ] && { echo "ERROR $O/flanks.fai exists"; exit 1; }
cut -f1 $PAPER | tail -n +2 > $O/final.names
awk 'NR==FNR{k[$1]=1; next} ($1 in k)' $O/final.names $B/hprcv2.1Mb.telo_500kb_trimmed.fa.gz.fai > $O/flanks.fai
echo "final names $(wc -l < $O/final.names), fai lines $(wc -l < $O/flanks.fai)"
[ "$(wc -l < $O/flanks.fai)" -eq 18794 ]
cd $K
j=$(FAI=$O/flanks.fai PARTS=$O/parts sbatch --parsable --export=ALL --array=1-10 --exclude=octopus05,octopus06,octopus07 kmerall_parts_set.sbatch 10)
echo "parts $j"
FAI=$O/flanks.fai PAPER=$PAPER PARTS=$O/parts sbatch --parsable --export=ALL --dependency=afterok:$j --exclude=octopus05,octopus06,octopus07 kmerall_controller_set.sbatch $O/run 5000 10 30
