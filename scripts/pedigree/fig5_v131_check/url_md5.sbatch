#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 1
#SBATCH --mem=2G
#SBATCH -t 4:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J urlmd5
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/urlmd5.%j.log
# md5 of the v1.3.1 FASTA files now at the public URL (streamed, not stored) vs release_v1.3.1-patch1/for_collaborators/input_md5.tsv.
set -euxo pipefail
P=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/release_v1.3.1-patch1; U=https://public.gi.ucsc.edu/~mcechova/pedigree/assemblies/v1.3.1
echo "[$(date -Is)] start on $(hostname)"
for s in PAN010 PAN011 PAN027 PAN028; do for h in 1 2; do f=${s}_hap${h}.polished.v1.3.1.fasta
  m=$(curl -fsSL --retry 5 --retry-delay 10 "$U/$f" | md5sum | cut -d' ' -f1); e=$(awk -F'\t' -v f=$f '$1 == f {print $2}' $P/for_collaborators/input_md5.tsv)
  echo "[$(date -Is)] $f URL $m, ours $e, $([ "$m" = "$e" ] && echo same || echo DIFFERENT)"; done; done
echo "[$(date -Is)] DONE"
