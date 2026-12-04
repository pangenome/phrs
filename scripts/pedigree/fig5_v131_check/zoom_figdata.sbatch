#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 1:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J zoomdata
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/zoomdata.%j.log
# zoom_figdata.py on release_v1.3.1-patch1 (6 largest G1 changes) -> release_v1.3.1-patch1/zoom_data
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; echo "[$(date -Is)] start on $(hostname)"
python3 $D/scripts_tmp/zoom_figdata.py $D/release_v1.3.1-patch1 6 $D/release_v1.3.1-patch1/zoom_data
wc -l $D/release_v1.3.1-patch1/zoom_data/*; echo "[$(date -Is)] DONE"
