#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 0:30:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
# cenSat annotation of the 4 WashU samples lifted from v1.3.1 (annot_v131b) to a release through its chains (lift_censat_patch1.py).
# usage: sbatch lift_annot.sbatch SCRIPT D CHAIN_DIR CHAIN_TAG OUT_DIR(new)
set -euxo pipefail
S=$1; D=$2; C=$3; TAG=$4; O=$5
[ ! -e $O ] || { echo "ERROR $O exists"; exit 1; }
echo "[$(date -Is)] host $(hostname) script $S chains $C tag $TAG out $O"
for s in PAN010 PAN011 PAN027 PAN028; do
  python3 $S $s $D/annot_v131b/$s.polished.diploid.cenSat.bed $C $O $TAG 2> $O.$s.lift.log
  mv $O.$s.lift.log $O/$s.lift.log; head -2 $O/$s.lift.log
  echo "[$(date -Is)] $s rows $(wc -l < $O/$s.polished.diploid.cenSat.bed), active HOR $(wc -l < $O/$s.polished.cenSat.active_hor.bed), moved $(grep -ci 'gap' $O/$s.lift.log)"; done
echo "[$(date -Is)] DONE"
