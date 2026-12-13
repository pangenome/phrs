#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 1
#SBATCH --mem=2G
#SBATCH -t 2:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J p1md5
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/p1md5.%j.log
# md5 of every assembly in release_v1.3.1-patch1 vs manifest.tsv (else ERROR).
set -euxo pipefail
P=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/release_v1.3.1-patch1; cd $P; echo "[$(date -Is)] start on $(hostname)"
tail -n +2 manifest.tsv | while IFS=$'\t' read -r v sm h path bytes n bp md5; do
  m=$(md5sum "$path" | cut -d' ' -f1); s=$(stat -c %s "$path")
  echo "$path md5 $m manifest $md5 bytes $s manifest $bytes $([ "$m" = "$md5" ] && [ "$s" = "$bytes" ] && echo OK || echo ERROR)"
  [ "$m" = "$md5" ] && [ "$s" = "$bytes" ]
done; echo "[$(date -Is)] DONE"
