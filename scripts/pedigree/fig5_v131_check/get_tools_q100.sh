#!/bin/bash
# Tools for the Q100-style correction, on lambda01: DeepTrio 1.10.0 GPU and HMM-Flagger v1.2.1 images (pinned by digest, Docker Hub,
# looked up 2026-12-05), Winnowmap v2.03 (latest GitHub release) built from source. Built on /scratch, then moved to washu_v131.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; W=/scratch/$USER/tmp/phrs/tools; mkdir -p $W/cache $W/tmp
export APPTAINER_CACHEDIR=$W/cache APPTAINER_TMPDIR=$W/tmp
echo "[$(date -Is)] start on $(hostname), apptainer $(apptainer --version)"
apptainer pull $W/deeptrio_1.10.0-gpu.sif docker://google/deepvariant@sha256:7ebb09ee76879002e52f65245b717c182fa94fc1b841abd411cb92eaea68fce5
apptainer pull $W/flagger_v1.2.1.sif docker://mobinasri/flagger@sha256:5c2e23742ff2c5f3f567e5e864137d23fcbe341f9c03e92551e82bcd8b3f8c56
apptainer exec $W/deeptrio_1.10.0-gpu.sif /opt/deepvariant/bin/deeptrio/run_deeptrio --version
apptainer exec $W/flagger_v1.2.1.sif sh -c 'ls /home/programs/bin 2>/dev/null | head; which hmm_flagger 2>/dev/null' || { echo "ERROR flagger image has no expected binaries"; exit 1; }
cd $W && curl -sL -o winnowmap-2.03.tar.gz https://github.com/marbl/Winnowmap/archive/refs/tags/v2.03.tar.gz && tar xzf winnowmap-2.03.tar.gz && cd Winnowmap-2.03 && make -j 16 > make.log 2>&1
./bin/winnowmap --version; ./bin/meryl --version 2>&1 | head -1
mkdir -p $D/containers $D/scripts_tmp/winnowmap-2.03
cp $W/deeptrio_1.10.0-gpu.sif $W/flagger_v1.2.1.sif $D/containers/; cp -r bin $D/scripts_tmp/winnowmap-2.03/
md5sum $W/*.sif $D/containers/deeptrio_1.10.0-gpu.sif $D/containers/flagger_v1.2.1.sif
echo "[$(date -Is)] DONE"
