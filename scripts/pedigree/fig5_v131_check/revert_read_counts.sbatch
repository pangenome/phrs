#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 6:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11,tux05
#SBATCH -J rvreads
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/rvreads.%j.log
# Read counts at every difference put back to the released allele (revert_read_counts.py) on the reverts.tsv of the patch1 finals
# (scripts_tmp/g1_finals_patch1.tsv: DIR/../reverts.tsv). out: release_v1.3.1-patch1/tables/reverts_read_counts.tsv (must not exist).
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; O=release_v1.3.1-patch1/tables/reverts_read_counts.tsv
[ -e $O ] && { echo "ERROR $O exists"; exit 1; }
echo "[$(date -Is)] start on $(hostname)"
R=$(tail -n +2 scripts_tmp/g1_finals_patch1.tsv | awk -F"\t" '{print $3 "/../reverts.tsv"}' | tr "\n" " ")
python3 scripts_tmp/revert_read_counts.py /gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools $D $R > $O.tmp; mv $O.tmp $O
echo "[$(date -Is)] DONE $(($(wc -l < $O) - 1)) differences"
