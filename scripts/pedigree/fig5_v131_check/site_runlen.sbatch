#!/bin/bash
#SBATCH -c 2 --mem=8G -t 1:00:00 --exclude=octopus07
# usage: sbatch -o LOG site_runlen.sbatch SAMPLE HAP CHROM POS132   (homopolymer length read by read at one v1.3.2 site)
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131
ST=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
echo "[$(date -Is)] host $(hostname) args $* $($ST --version | head -1) python $(python3 --version)"
python3 $D/v132/scripts/site_runlen.py $D "$1" "$2" "$3" "$4" $ST
echo "[$(date -Is)] exit 0"
