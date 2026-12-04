#!/bin/bash
# Caller variants on the final flank set (18,794 flanks, wfmash -F 0.01 PAFs), same inputs as phr500final33 (submit_final33.sh):
# R1-M8 repeat-masked calls (mask after alignment: sat+tel, sat+tel+te) and R3-M6 thresholds (identity 0.97, 0.99; >= 3, >= 10 alignments).
# Runs after the wfmash array 2926910. Caller = find-multichr-regions-incremental.py with --mask (checked identical to the paper caller
# without --mask on pilot40: t40old vs t40new, same md5 of calls and per-window tables).
set -euxo pipefail
P=/moosefs/guarracino/HPRCv2/PHR_III; C=$P/flank5mb/check; M=$C/mask; W=$P/pggb_final33
IM=/gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg
[ $(wc -l < $W/keep18794.txt) -eq 18794 ]
declare -A EX=([masksattel]="--mask $M/flanks500k.repmask.tsv.gz --mask-classes sat,tel" [masksatelte]="--mask $M/flanks500k.repmask.tsv.gz --mask-classes sat,tel,te"
  [id097]="--min-identity 0.97" [id099]="--min-identity 0.99" [cnt3]="--min-count 3" [cnt10]="--min-count 10")
for v in masksattel masksatelte id097 id099 cnt3 cnt10; do
  sbatch --parsable --dependency=afterok:2926910 -p tux --mem=600G -J phr33$v -o $C/logs/phr33$v.%j.log $M/flank5mb_phr_call.sbatch \
    --paf-dir $P/flank5mb/xpF/pafset_allF001 --prefix hprcv2.1Mb.telo_500kb_trimmed.all-vs- --keep $W/keep18794.txt --sequences $W/keep18794.txt \
    --fai $P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz.fai --max 500000 --impg $IM --caller $M/find-multichr-regions-incremental.py \
    --extra "${EX[$v]}" --out $C/out/w500final33.$v.f773342
done
