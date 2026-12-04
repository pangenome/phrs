#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 4:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J err_nature
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/err_nature.%j.log
# error_nature.py for v1.1 and v1.3.1; reads only; small TSV/BED to corrected_release/nature/
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; T=$D/scripts_tmp; O=$D/corrected_release/nature_f
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; MM=$T/minimap2-2.31/minimap2
W=$(mktemp -d /scratch/$USER/tmp/phrs/errnat.XXXX); trap 'rm -rf "$W"' EXIT; export TMPDIR=$W
mkdir -p $O; echo "[$(date -Is)] start on $(hostname), work $W"
$MM --version
for v in v1.1 v1.3.1; do
  echo "[$(date -Is)] $v start"
  python3 $T/error_nature.py $S $MM $D $D/corrected_release/tables_repo/$v $W/${v}
  cp $W/${v}.nature.tsv $W/${v}.errors.bed $O/
  echo "[$(date -Is)] $v done: $(wc -l < $O/${v}.errors.bed) BED lines"
done
echo "[$(date -Is)] end"
