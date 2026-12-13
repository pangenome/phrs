#!/bin/bash
# Second part of get_tools_q100.sh: the Winnowmap v2.03 source build failed on lambda01 (glibc has no sys/sysctl.h, meryl system.C),
# so use the bioconda container winnowmap 2.03--h5ca1c30_4 (quay.io, pinned by digest, looked up 2026-12-05). Copy the 3 images to
# washu_v131/containers and check md5 after the copy.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; W=/scratch/$USER/tmp/phrs/tools
export APPTAINER_CACHEDIR=$W/cache APPTAINER_TMPDIR=$W/tmp
echo "[$(date -Is)] start"
apptainer pull $W/winnowmap_2.03.sif docker://quay.io/biocontainers/winnowmap@sha256:3ab994c4f1c719915d0913652b77ec4cbf1ffd35690576401f78c67857213abf
apptainer exec $W/winnowmap_2.03.sif winnowmap --version; apptainer exec $W/winnowmap_2.03.sif meryl --version 2>&1 | head -1
for f in deeptrio_1.10.0-gpu.sif flagger_v1.2.1.sif winnowmap_2.03.sif; do
  cp $W/$f $D/containers/$f.part; a=$(md5sum < $W/$f | cut -c1-32); b=$(md5sum < $D/containers/$f.part | cut -c1-32)
  [ "$a" = "$b" ] || { echo "ERROR md5 $f $a != $b"; exit 1; }; mv $D/containers/$f.part $D/containers/$f; echo "[$(date -Is)] $f copied, md5 $a"; done
echo "[$(date -Is)] DONE"
