#!/bin/bash
# Hi-C mapping-quality sweep (user 2026-12-21): the paper's MAPQ >= 2 analysis (simhic_final33, run_simchain.sh fin, S24 madmax0) repeated at
# MAPQ >= 1, 5, 10, 20 and 30 on both reads, for HG002 and CHM13, with the same scripts, inputs and environment:
#   1. hic_mapq_filter.sbatch on the real allValidPairs, thresholds 5 10 20 30 (MAPQ 1 and 2 matrices already in X/mapq), logs kept pairs
#   2. rebalance_stats.sbatch --balance-args "--mad-max 0" on every threshold (50 and 20 kb; Mantel in stats_R/*global_test.tsv)
#   3. sim_hic_rates.v2.py on the realistic null simulations (null_wprof_pk40, chm13_null_wprof_pk40), thresholds 0 1 2 5 10 20 30:
#      share of simulated reads placed in the PHR of another arm at each threshold
# Writes only in X/mapq_sweep (scripts of this sweep in X/mapq_sweep_scripts). Run on octopus01.
set -euxo pipefail
P=/moosefs/guarracino/HPRCv2/PHR_III; X=$P/simhic_final33; HC=$P/HiC; O=$X/mapq_sweep; L=$O/logs
[ -z "$(ls -A $O 2>/dev/null | grep -v "^logs$")" ] || { echo "ERROR $O holds results"; exit 1; }; mkdir -p $L
PHR_TSV=$P/flank5mb/check/out/w500final33.f773342.calls.tsv; SIM_SRC=$(ls $P/pggb_final33/pggb/*.smooth.final.similarity.tsv.gz); [ $(echo "$SIM_SRC" | wc -l) -eq 1 ]
EXP="ALL,SIMQ=$X,SIMA=$X/analysis/community_based,PHR_TSV=$PHR_TSV,SIM_TSV=$X/inputs/$(basename $SIM_SRC),SEQ_COMMS=$P/similarity/hprcv2.1Mb.subtelo.arm-leiden.communities.tsv,ARM_DIST=$P/pggb_final33/cascade/arm_dist_matrix.tsv"
[ -s $X/inputs/$(basename $SIM_SRC).arm_pair_jaccard.tsv ] || { echo "ERROR no similarity cache in X/inputs"; exit 1; }
XN=octopus02,octopus05,octopus06,octopus07
PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3
for g in HG002 CHM13; do s=${g,,}
  f=$(sbatch --parsable -p workers,tux -x $XN -J mqs_$s -o $L/filter_$s.%j.log $X/hic_mapq_filter.sbatch --pairs $HC/$g/hicpro_output/hic_results/data/001/001.allValidPairs --sizes $HC/$g/chrom.sizes --thresholds "5 10 20 30" --out $O/$g)
  echo -e "filter\t$g\t$f"
  for t in 1 5 10 20 30; do mc=$O/$g.mapq$t.mcool; dep="--dependency=afterok:$f"; [ $t = 1 ] && { mc=$X/mapq/$g.mapq1.mcool; dep=""; }
    j=$(sbatch --parsable $dep -p workers,tux -x $XN --export=$EXP -J mqs_${s}_$t -o $L/rebal_${s}_$t.%j.log $X/rebalance_stats.sbatch --sample $g --mcool $mc --fai $HC/$g/$g.fa.gz.fai --domains $X/${s}_null.domains.tsv --balance-args "--mad-max 0" --out $O/rebalance/${s}_mapq${t}_madmax0)
    echo -e "rebalance\t$g\t$t\t$j"; done
done
for d in null_wprof_pk40 chm13_null_wprof_pk40; do
  j=$(sbatch --parsable -p workers,tux -x $XN -J mqs_rates_$d -o $L/rates_$d.%j.log $X/mapq_sweep_scripts/mapq_sweep_rates.sbatch $X/$d $O/rates_$d.tsv); echo -e "rates\t$d\t$j"; done
