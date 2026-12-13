#!/bin/bash
# Download read files to lambda01 /scratch, then move them one at a time to moosefs.
# usage: nohup bash reads_download_lambda.sh LIST [LIST ...] > LOG 2>&1 &
# LIST rows (header first): person hg run platform model bases file bytes md5 url dest (dest relative to washu_v131).
# Downloader: one file at a time with aria2c, 16 connections (16 S3 streams measured 392 MB/s from lambda01), md5 checked on /scratch,
# waits while /scratch holds more than MAXGB of files not yet moved. Mover (background, one file at a time): cp to DEST.part on moosefs,
# md5 read back from moosefs (moosefs lost writes before), rename to DEST, then delete the /scratch copy. A DEST already on moosefs with
# the right size and md5 is skipped. Any error stops the script.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; S=/scratch/$USER/tmp/phrs/dl.$(date +%Y%m%d_%H%M%S); MAXGB=500; mkdir -p $S; Q=$S/queue.tsv; : > $Q
log () { echo "[$(date -Is)] $*"; }
ok () { [ "$(stat -c %s $1)" = "$2" ] && [ "$(md5sum < $1 | cut -c1-32)" = "$3" ]; }
mover () {
  local i=1
  while true; do
    l=$(sed -n "${i}p" $Q)
    if [ -z "$l" ]; then [ -e $S/downloads.done ] && { log "mover: all $((i - 1)) files moved"; return 0; }; sleep 30; continue; fi
    IFS=$'\t' read -r src dest bytes md5 <<< "$l"; log "mover: start $src -> $D/$dest"; mkdir -p $(dirname $D/$dest)
    cp $src $D/$dest.part; ok $D/$dest.part $bytes $md5 || { log "ERROR mover: md5 or size on moosefs differs for $dest"; return 1; }
    mv $D/$dest.part $D/$dest; rm $src; log "mover: done $dest ($bytes bytes, md5 verified on moosefs)"; i=$((i + 1))
  done
}
mover & MP=$!
log "start on $(hostname), lists $*, scratch $S, max backlog $MAXGB GB, aria2c $(aria2c --version | head -1)"
n=0; skip=0
for L in "$@"; do
  while IFS=$'\t' read -r person hg run platform model bases file bytes md5 url dest; do
    [ "$person" = person ] && continue; kill -0 $MP || { log "ERROR mover died"; exit 1; }
    if [ -e $D/$dest ]; then ok $D/$dest $bytes $md5 && { log "skip $dest: on moosefs, verified"; skip=$((skip + 1)); continue; }; log "ERROR $D/$dest exists with other size or md5"; exit 1; fi
    while [ $(du -s --block-size=1G $S | cut -f1) -gt $MAXGB ]; do kill -0 $MP || { log "ERROR mover died"; exit 1; }; sleep 60; done
    f=$S/$run/$file; mkdir -p $S/$run; log "download $person $run $model $file ($bytes bytes) from ${url/https:/http:}"
    aria2c -q -x 16 -s 16 -k 64M --file-allocation=none --max-tries=100 --retry-wait=30 -c -d $S/$run -o $file ${url/https:/http:}
    ok $f $bytes $md5 || { log "ERROR $f size or md5 differs from the manifest"; exit 1; }
    printf '%s\t%s\t%s\t%s\n' $f $dest $bytes $md5 >> $Q; n=$((n + 1)); log "downloaded and verified $run $file, queued for moosefs ($n so far)"
  done < $L
done
touch $S/downloads.done; log "downloads done: $n downloaded, $skip already on moosefs; waiting for the mover"
wait $MP; log "ALL DONE"
