#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 6:00:00
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# Reads of contact_reads.py (parts of one file, or one table) split by the loci of a domain table, one output. usage: sbatch contact_control_split.sbatch DOMAINS_TSV OUT_TSV_GZ READS_TSV_GZ [READS_TSV_GZ ...]
set -euxo pipefail
D=$1; O=$2; shift 2; date; hostname; [ ! -e $O ]; ls -la $@
(zcat $1 | head -n 1 || true; for f in $@; do zcat $f | awk -F'\t' 'NR == FNR {if (FNR > 1) s[$1] = 1; next} FNR > 1 && ($3 in s)' $D -; done) | gzip -3 > $O.part; zcat $O.part | wc -l; mv $O.part $O; date; echo done
