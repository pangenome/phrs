#!/bin/bash
# Copy target-centric PAFs from moosefs to node /scratch. With KEEP (final set) keep only the records whose query (col 1)
# is in KEEP, as the final PHR call w500final33 did (flank5mb_phr_call.sbatch --keep), and count kept/total while filtering.
# usage: stage_pafs.sh LIST KEEP|- DEST THREADS     LIST: source paths (one per line); DEST gets the files and DEST.counts
set -euxo pipefail
LIST=$1; KEEP=$2; DEST=$3; N=$4
log () { echo "[$(date '+%F %T %Z')] $*"; }
mkdir -p $DEST; t0=$(date +%s)
log "stage $(wc -l < $LIST) PAFs from $LIST to $DEST, keep ${KEEP}, $N threads"
while read f; do [ -s $f ] || { log "ERROR missing or empty $f"; exit 1; }; done < $LIST
if [ "$KEEP" = "-" ]; then
  xargs -a $LIST -P $N -n 50 cp -t $DEST/
else
  BGZ=/gnu/store/5xl62kic8mrb9p0sdwzf1wrf1cb0ar0y-htslib-1.19/bin/bgzip
  mkdir -p $DEST.cnt; export KEEP BGZ DEST
  xargs -a $LIST -P $N -I{} bash -c 'set -eo pipefail; b=$(basename {}); zcat {} | awk -F"\t" -v c=$DEST.cnt/$b "NR == FNR {k[\$1]; next} {n++} (\$1 in k) {m++; print} END {print m + 0, n + 0 > c}" $KEEP - | $BGZ > $DEST/$b'
  find $DEST.cnt -type f -exec cat {} + | awk '{m += $1; n += $2; f++} END {print f, m, n}' > $DEST.counts
  log "filtered $(cut -d' ' -f1 $DEST.counts) PAFs: kept $(cut -d' ' -f2 $DEST.counts) of $(cut -d' ' -f3 $DEST.counts) records (query in $KEEP; dropped = query is an excluded end)"
fi
n=$(find $DEST -maxdepth 1 -name '*.paf.gz' | wc -l); [ $n -eq $(wc -l < $LIST) ] || { log "ERROR staged $n of $(wc -l < $LIST)"; exit 1; }
log "staged $n PAFs, $(du -sh $DEST | cut -f1), $(( $(date +%s) - t0 )) s"
