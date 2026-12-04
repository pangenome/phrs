#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 4:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J fixfig
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/fixfig.%j.log
# End-fix figure data (fixes_figdata.py) on the v1.3.1-patch1 finals (g1_finals_patch1.tsv, merqury tag v131p1rv) -> release_v1.3.1-patch1/figdata
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; T=$D/scripts_tmp; cd $D
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; MM=$T/minimap2-2.31/minimap2
echo "[$(date -Is)] start on $(hostname)"; $MM --version
python3 $T/fixes_figdata.py $S $MM $D $D/release_v1.3.1-patch1/figdata $T/g1_finals_patch1.tsv v131p1rv
ls -l $D/release_v1.3.1-patch1/figdata; echo "[$(date -Is)] DONE"
