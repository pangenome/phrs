#!/bin/bash
# The paper's contact statistics (contact_stats.sbatch, default balance as in the paper) on the CiFi or Pore-C matrices of the mapping-quality sweep, 50 and 20 kb.
# usage: submit_sweep_stats.sh cifi|porec [JOB]   (JOB: start after this mapping job succeeds). Writes X/mapq_sweep/ASSAY/mqT/stats_R
set -euxo pipefail
A=$1; P=/moosefs/guarracino/HPRCv2/PHR_III; X=$P/simhic_final33; O=$X/mapq_sweep/$A; D=${2:+--dependency=afterok:$2}
SIM_SRC=$(ls $P/pggb_final33/pggb/*.smooth.final.similarity.tsv.gz); [ $(echo "$SIM_SRC" | wc -l) -eq 1 ]
EXP="ALL,SIMQ=$X,SIMA=$X/analysis/community_based,PHR_TSV=$P/flank5mb/check/out/w500final33.f773342.calls.tsv,SIM_TSV=$X/inputs/$(basename $SIM_SRC),SEQ_COMMS=$P/similarity/hprcv2.1Mb.subtelo.arm-leiden.communities.tsv,ARM_DIST=$P/pggb_final33/cascade/arm_dist_matrix.tsv"
for t in 1 2 5 10 20 30; do for r in 50000 20000; do M=$O/mq$t/$A.mcool; [ -n "$D" ] || [ -s $M ]
  j=$(sbatch --parsable $D -p workers,tux -x octopus02,octopus05,octopus06,octopus07 --mem=24G -t 2:00:00 --export=$EXP -J mqst_${A}_${t}_$r -o $X/mapq_sweep/logs/stats_${A}_${t}_$r.%j.log $X/contact_stats.sbatch --sample HG002_$A --matrix $M --resolution $r --fai $P/HiC/HG002/HG002.fa.gz.fai --out $O/mq$t/stats_$r)
  echo -e "$A\t$t\t$r\t$j"; done; done
