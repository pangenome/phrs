#!/bin/bash
#SBATCH -p workers
#SBATCH -c 2
#SBATCH --mem=4G
#SBATCH -t 2-00:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J readsdl
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/readsdl.%A_%a.log
# One file of a download list (sbatch --array=1-N%4 reads_download.sbatch LIST): LIST rows = person, hg, run, platform, model, bases,
# file, bytes, md5, url, dest (reads_manifest.py columns + destination path relative to washu_v131). Download to DEST.part with HTTP
# range resume (http:// S3, the tux/worker nodes lack a CA bundle; the md5 of SRA/S3 checks the bytes), size and md5 must match, then
# rename to DEST. A DEST that exists with the right size and md5 is left as is.
set -euxo pipefail
L=$1; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D
IFS=$'\t' read -r person hg run platform model bases file bytes md5 url dest < <(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" $L)
[ -n "$dest" ] || { echo "ERROR no row $SLURM_ARRAY_TASK_ID in $L"; exit 1; }
log () { echo "[$(date -Is)] $*"; }; log "start $person $run $file ($bytes bytes, md5 $md5) -> $dest on $(hostname)"
if [ -e $dest ]; then [ "$(stat -c %s $dest)" = "$bytes" ] && [ "$(md5sum < $dest | cut -c1-32)" = "$md5" ] && { log "present and verified"; exit 0; }; echo "ERROR $dest exists with other size or md5"; exit 1; fi
mkdir -p $(dirname $dest)
python3 - ${url/https:/http:} $dest.part $bytes <<'PY'
import os, sys, time, urllib.request
url, path, size = sys.argv[1], sys.argv[2], int(sys.argv[3]); tries = 0
while True:
    done = os.path.getsize(path) if os.path.exists(path) else 0
    if done >= size: break
    try:
        req = urllib.request.Request(url, headers={"Range": f"bytes={done}-"} if done else {})
        with urllib.request.urlopen(req, timeout=300) as r, open(path, "ab") as o:
            while True:
                b = r.read(1 << 24)
                if not b: break
                o.write(b)
    except Exception as e:
        tries += 1; sys.stderr.write(f"retry {tries} at {done} bytes: {e!r}\n")
        if tries > 200: raise
        time.sleep(60)
if os.path.getsize(path) != size: sys.exit(f"ERROR size {os.path.getsize(path)} != {size}")
sys.stderr.write(f"downloaded {size} bytes after {tries} retries\n")
PY
m=$(md5sum < $dest.part | cut -c1-32); [ "$m" = "$md5" ] || { echo "ERROR md5 $m != $md5"; exit 1; }
mv $dest.part $dest; log "DONE $run $file verified"
