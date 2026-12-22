#!/bin/bash
#SBATCH -J tract9qk
#SBATCH -p workers,tux
#SBATCH -c 8
#SBATCH --mem=12G
#SBATCH -t 0:30:00
#SBATCH -x octopus02,octopus05,octopus06,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/tract_9q/tract9qk.%j.log
# Run tract_kmers.py on the 9q and 3q final flanks and on the PAN011 ends (known answers: PAN011#2 chr9q all, PAN011#1 chr9q none).
set -euxo pipefail
P=/moosefs/guarracino/HPRCv2/PHR_III; O=$P/tract_9q; A=$P/pedigrees/washu_v131/release_v1.3.2/assemblies; PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3
S=$(ls /gnu/store/*samtools-1.19*/bin/samtools | head -1); W=/scratch/guarracino/tmp/phrs/tract9qk.$SLURM_JOB_ID; mkdir -p $W; trap 'rm -rf $W' EXIT; cd $W; date; hostname
$S faidx "$A/PAN027#2.fa.gz" "PAN027#2#chr9:136175665-136195664" > tract.fa
for h in 1 2; do for c in chr9 chr3; do L=$(awk -v n="PAN011#$h#$c" '$1 == n {print $2}' "$A/PAN011#$h.fa.gz.fai"); $S faidx "$A/PAN011#$h.fa.gz" "PAN011#$h#$c:$((L-499999))-$L"; done; done > ped.fa
grep -E '_chr(9|3)_qarm$' $P/pggb_final33/keep18794.txt > sel.txt; split -n l/8 sel.txt part.
for f in part.*; do ( $S faidx -r $f $P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz > $f.fa; $PY $O/tract_kmers.py tract.fa $f.fa $f.tsv ) & done; wait
for f in part.??; do [ $(($(wc -l < $f) + 1)) -eq $(wc -l < $f.tsv) ]; done
$PY $O/tract_kmers.py tract.fa ped.fa $O/pedigree.kmers.tsv; { sed -n 1p part.aa.tsv; for f in part.??.tsv; do tail -n +2 $f; done; } > $O/flanks_9q_3q.kmers.tsv; wc -l $O/flanks_9q_3q.kmers.tsv; cat $O/pedigree.kmers.tsv; date; echo done
