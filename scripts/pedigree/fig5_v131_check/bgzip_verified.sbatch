#!/usr/bin/env bash
#SBATCH -p workers,tux
#SBATCH -c 16
#SBATCH --mem=16G
#SBATCH -t 3-00:00:00
#SBATCH --exclude=octopus05,octopus06,octopus11
# bgzip -l 9 -@ 16 with verification, for uncompressed FASTA/GFF3/PAF under PHR_III (list made from a full file listing,
# excluding colleague folders, g1, inputs of reported analyses, folders to delete, files changed in the last day).
# usage: sbatch --array=1-K%2 bgzip_verified.sbatch LIST K   (task i takes lines i, i+K, ...; paths relative to PHR_III)
# Per file: md5 of the original, bgzip -l 9 -@ 16 to FILE.gz.part, bgzip -t, md5 of the decompressed copy; only when the two
# md5 agree: mv to FILE.gz, remove FILE (and its old .fai, which no longer fits), then samtools faidx for .fa (.fai + .gzi).
set -euxo pipefail
mkdir -p /scratch/$USER/tmp/phrs; cd /moosefs/guarracino/HPRCv2/PHR_III; S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; BG=$HOME/.local/bin/bgzip
log () { echo "[$(date '+%F %T')] $*"; }
$BG --version | head -1
awk -v i=$SLURM_ARRAY_TASK_ID -v k=$2 '(NR - i) % k == 0' $1 > /scratch/$USER/tmp/phrs/bgz.$SLURM_JOB_ID.$SLURM_ARRAY_TASK_ID.list
n=0; while read -r f; do
  [ -f "$f" ] || { log "ERROR missing $f"; exit 1; }; [ ! -e "$f.gz" ] || { log "ERROR $f.gz exists"; exit 1; }
  s0=$(stat -c %s "$f"); m0=$(md5sum < "$f" | cut -d' ' -f1)
  $BG -l 9 -@ 16 -c "$f" > "$f.gz.part"; $BG -t "$f.gz.part"; m1=$($BG -dc -@ 16 "$f.gz.part" | md5sum | cut -d' ' -f1)
  [ "$m0" = "$m1" ] || { log "ERROR md5 differs for $f"; exit 1; }
  mv "$f.gz.part" "$f.gz"; rm "$f"; [ ! -e "$f.fai" ] || rm "$f.fai"
  case "$f" in *.fa|*.fasta) $S faidx "$f.gz";; esac
  n=$((n + 1)); log "$n $f: $s0 -> $(stat -c %s "$f.gz") bytes, md5 $m0 verified"
done < /scratch/$USER/tmp/phrs/bgz.$SLURM_JOB_ID.$SLURM_ARRAY_TASK_ID.list
log "DONE $n files"
