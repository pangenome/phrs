#!/bin/bash
# R1-M8 per-arm detection power, full grid: 7 PHR-free arms (insert at the telomere) and 3 PHR-bearing controls (insert right after
# the haplotype's PHR), donor 16q, L 5, 20, 50 kb, identity 0.95, 0.97, 0.99, 40 targets per condition (same targets for every L
# and D of an arm, seed 20261205). Three dependent arrays: preparation (one task per condition, spike_prep.sbatch), alignment
# (one task per condition and target, spike_wfmash.sbatch, at most THR at a time) and call (one task per condition,
# flank5mb_phr_call.sbatch on the 40 target PAFs, a lower bound of the full call because impg also uses reverse records).
# usage: bash submit_power.sh THR
set -euxo pipefail
THR=$1; P=/moosefs/guarracino/HPRCv2/PHR_III; W=$P/flank5mb/power; S=$W/scripts; FA=$P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz
IM=/gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg; CL=$P/flank5mb/check/mask/find-multichr-regions-incremental.py
mkdir -p $W/grid $W/logs; C=$W/grid/conditions.tsv; : > $C
for a in chr2_p:telomere chr3_p:telomere chr5_p:telomere chr8_q:telomere chr11_q:telomere chr14_q:telomere chr18_q:telomere chr4_p:after_phr chr12_p:after_phr chr17_p:after_phr; do
  for L in 5000 20000 50000; do for D in 0.95 0.97 0.99; do
    printf '%s\t%s\t%s\t%s\t%s\n' "$W/grid/${a%%:*}_${a##*:}_${L}_${D}" "${a%%:*}" "$L" "$D" "${a##*:}" >> $C
  done; done
done
N=$(wc -l < $C); echo "conditions $N"
T=$W/grid/tasks.tsv; awk -F'\t' '{for (i = 1; i <= 40; i++) print $1 "\t" i}' $C > $T; echo "alignment tasks $(wc -l < $T)"
A=$(sbatch --parsable --array=1-$N%20 -o $W/logs/gprep.%A_%a.log $S/power_prep.sbatch $C)
B=$(sbatch --parsable --dependency=afterok:$A --array=1-$(wc -l < $T)%$THR -o $W/logs/gwf.%A_%a.log $S/power_wf.sbatch $T $FA)
E=$(sbatch --parsable --dependency=afterok:$B --array=1-$N%10 -o $W/logs/gcall.%A_%a.log $S/power_call.sbatch $C $FA.fai $IM $CL)
echo "prep $A, alignment $B, call $E"
