#!/bin/bash
#SBATCH -J cpggb
#SBATCH -w octopus02
#SBATCH -p allnodes
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 04:00:00
# Backup of the clean28 500 kb pggb final graph and similarity from octopus02 /scratch to moosefs; each copy checked with cmp.
set -euxo pipefail
S=/scratch/guarracino/pggb_clean28/pggb; O=/moosefs/guarracino/HPRCv2/PHR_III/pggb_clean28/pggb_final; mkdir -p $O
date
for f in $S/*.smooth.final.og $S/*.smooth.final.gfa $S/*.smooth.final.similarity.tsv.gz $S/*.params.yml $S/*.log; do
  b=$(basename $f); cp $f $O/$b.part; cmp $f $O/$b.part; mv $O/$b.part $O/$b; echo "copied $b $(stat -c %s $O/$b) bytes"
done
ls -la $O; date
