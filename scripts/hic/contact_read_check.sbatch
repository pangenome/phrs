#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 32
#SBATCH --mem=60G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# usage: [SAMPLE=chm13] SCRIPTS=DIR sbatch contact_read_check.sbatch OUT_TSV READS_TSV_GZ [READS_TSV_GZ ...]
set -euxo pipefail
O=$1; shift; X=/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33; date; hostname; [ ! -e $O ]; ls -la $@
/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3 ${SCRIPTS:?}/contact_read_check.py $(echo $@ | tr ' ' ,) $X/${SAMPLE:=hg002}_null.domains.tsv $X/${SAMPLE}_null.ext.fa.gz $O.part; wc -l $O.part; mv $O.part $O; date; echo done
