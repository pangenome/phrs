#!/bin/bash
#SBATCH -J terratandem
#SBATCH -p workers
#SBATCH -c 24
#SBATCH --mem=24G
#SBATCH -t 1:00:00
#SBATCH -x octopus02,octopus05,octopus06,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/terra_promoter/slurm-%j.log
# 29 bp TERRA promoter unit in the first 10 kb inside the telomere of the 18,794 final-set flanks (tandem29.py).
set -euxo pipefail
P=/moosefs/guarracino/HPRCv2/PHR_III; FA=$P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz; O=$P/terra_promoter
ST=/gnu/store/02z0lccy5klz70a7z2d5fdaaljp3w3jz-samtools-1.19/bin/samtools
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3; export PYTHONPATH=/gnu/store/3kjr470qlch3hb5m6qddgid01fhk6cn8-python-numpy-1.26.4/lib/python3.11/site-packages
[ ! -e $O/tandem29.tsv ]; W=/scratch/guarracino/tmp/phrs/terratandem.$SLURM_JOB_ID; mkdir -p $W; trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
hostname; date; cp $FA $FA.fai $FA.gzi $W/
awk '{print $1 ($1 ~ /_parm$/ ? ":1-10000" : ":490001-500000")}' $P/pggb_final33/keep18794.txt > $W/reg.txt
$ST faidx -r $W/reg.txt $W/$(basename $FA) > $W/seg.fa
$PY $O/tandem29.py $W/seg.fa 24 > $W/tandem29.tsv; wc -l $W/tandem29.tsv; cp $W/tandem29.tsv $O/tandem29.tsv; date
