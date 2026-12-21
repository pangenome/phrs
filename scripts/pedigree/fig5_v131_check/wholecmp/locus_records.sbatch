#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH -t 2:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
# PAF records of one query interval in the raw and N=18-filtered PAFs of the pedigree scan, whole query chromosomes against 2 Mb pieces.
# usage: locus_records.sbatch QUERY START END OUT_DIR PAF...   (writes OUT_DIR/<basename of each PAF>.locus.paf, first 12 PAF columns + tags)
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
Q=$1; A=$2; B=$3; O=$4; shift 4; mkdir -p $O
for p in "$@"; do
  n=$(echo $p | sed 's#/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/##; s#/#__#g')
  echo "[$(date -Is)] $p -> $O/$n.locus.paf"
  /usr/bin/pigz -dc -p 4 $p | awk -F'\t' -v q="$Q" -v a=$A -v b=$B '$1 == q && $3 < b && $4 > a' > $O/$n.locus.paf
  echo "[$(date -Is)] records $(wc -l < $O/$n.locus.paf)"
done
