#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 6:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
# same-chromosome records over the runs of the whole-chromosome scan, raw and N=18-filtered PAFs of both scans
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
V=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132; C=$V/wholecmp; A=(); B=()
for t in pat:PAN027pat_vs_PAN011_joint:8 mat:PAN027mat_vs_PAN010_joint:4 kid:PAN028mat_vs_PAN027_joint:8; do IFS=: read -r T CID K <<< "$t"
  A+=($T:$V/whole_$T/raw_paf/$CID.frequency32.piece300000000.batches$K.paf.gz:$C/chm13/n18/$T/filtered_paf/$CID.18to18.paf.gz)
  B+=($T:$V/out_$T/raw_paf/$CID.frequency32.piece2000000.batches$K.paf.gz:$V/n18/$T/filtered_paf/$CID.18to18.paf.gz); done
python3 $C/scripts/run_same_chrom_cover.py $C/own/stats/pedigree_runs.runs.tsv $C/cover2.whole.tsv "${A[@]}"
python3 $C/scripts/run_same_chrom_cover.py $C/own/stats/pedigree_runs.runs.tsv $C/cover2.piece.tsv "${B[@]}"
