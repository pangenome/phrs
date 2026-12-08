#!/bin/bash
#SBATCH -c 2
#SBATCH --mem=4G
#SBATCH -t 2-00:00:00
# Copy node-local /scratch results to moosefs before the scratch copy is deleted.
# usage: sbatch -w NODE -p PART scratch_to_moosefs.sbatch SRC_DIR DST_DIR [BWLIMIT_KBPS, default 100000]
# rsync -a (size + mtime): files missing on DST or with another size or mtime are copied, so a truncated moosefs copy is replaced.
# Check after the copy: every file of SRC exists on DST with the same size (find -printf, comm), else exit 1.
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
SRC=${1%/}; DST=${2%/}; BW=${3:-100000}
log () { echo "[$(date -Is)] $*"; }
[ -d "$SRC" ] || { echo "ERROR $SRC is not a directory"; exit 1; }
log "host $(hostname) src $SRC ($(du -sh $SRC | cut -f1), $(find $SRC -type f | wc -l) files) dst $DST bwlimit $BW KB/s"
mkdir -p $DST
rsync -a --bwlimit=$BW --stats $SRC/ $DST/
W=$(mktemp -d /tmp/s2m.XXXX)
( cd $SRC && find . -type f -printf '%P %s\n' | sort ) > $W/src.txt
( cd $DST && find . -type f -printf '%P %s\n' | sort ) > $W/dst.txt
comm -23 $W/src.txt $W/dst.txt > $W/missing.txt
log "files in src $(wc -l < $W/src.txt), on dst with the same size $(( $(wc -l < $W/src.txt) - $(wc -l < $W/missing.txt) )), missing or other size $(wc -l < $W/missing.txt)"
[ -s $W/missing.txt ] && { head -20 $W/missing.txt; exit 1; }
rm -r $W
log DONE
