#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 1:00:00
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# Sequence of the regions written by contact_control_loci.py (DIR/{hg002,chm13}.{phr,control,both}_null.regions.txt). usage: sbatch contact_control_loci.sbatch DIR
set -euxo pipefail
D=$1; H=/moosefs/guarracino/HPRCv2/PHR_III/HiC; export PATH=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin:$PATH; date; hostname
for g in hg002 chm13; do for s in phr control both; do o=$D/$g.${s}_null.ext.fa.gz; [ ! -e $o ]; samtools faidx -r $D/$g.${s}_null.regions.txt $H/${g^^}/${g^^}.fa.gz | gzip > $o.part; [ $(zcat $o.part | grep -c '>') = $(wc -l < $D/$g.${s}_null.regions.txt) ]; mv $o.part $o; done; done; ls -la $D; date; echo done
