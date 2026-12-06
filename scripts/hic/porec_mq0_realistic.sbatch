#!/bin/bash
#SBATCH -c 8
#SBATCH -t 1-12:00:00
#SBATCH -p workers
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# Pore-C rerun with multi-mapping reads (porec_v2/mq0) against the realistic-error Pore-C simulation (porec_null_wprof,
# error rates and clipping from real reads): depth calibration (calibrate_artefact.py) and the paper's statistics on the
# matrix minus the expected artefact at 50 and 20 kb (corrected_res_stats.sbatch). The clean-simulation counterpart is
# rerun_followup.sh (calib hg002_porec_mq0_v2, corrected_res/hg002_porec_mq0).
# usage: sbatch porec_mq0_realistic.sbatch   (run in simhic; output names end in _wprof, new)
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
Q=${SIMQ:-/moosefs/guarracino/HPRCv2/PHR_III/simhic}; HC=/moosefs/guarracino/HPRCv2/PHR_III/HiC; A=${SIMA:-/moosefs/guarracino/HPRCv2/PHR_III/analysis/human/community_based}/50000bp
PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3; R=$Q/rerun_mapq/porec_v2; S=$Q/porec_null_wprof
for f in $Q/calib/hg002_porec_mq0_v2_wprof.summary.tsv $Q/corrected_res/hg002_porec_mq0_wprof; do [ -e $f ] && { echo "ERROR $f exists"; exit 1; }; done
echo "[$(date -Is)] host $(hostname); real $R/mq0/porec.mcool; sim $S/sim.mq0.mcool"
$PY $Q/calibrate_artefact.py $Q/hg002_null.domains.tsv $S/sim.mq0.mcool $R/mq0/porec.mcool $A/hg002_phr_pair_correlation.tsv $Q/calib/hg002_porec_mq0_v2_wprof
echo "[$(date -Is)] calibration done"
bash $Q/corrected_res_stats.sbatch --sample HG002_porec --domains $Q/hg002_null.domains.tsv --sim $S/sim.mq0.mcool --real $R/mq0/porec.mcool --fai $HC/HG002/HG002.fa.gz.fai --out $Q/corrected_res/hg002_porec_mq0_wprof
echo "[$(date -Is)] done"
