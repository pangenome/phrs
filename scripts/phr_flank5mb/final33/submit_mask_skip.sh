#!/bin/bash
# R1-M8 repeat-masked PHR calls with mostly masked windows SKIPPED (--masked-window skip): they neither pass nor count toward the
# four-failure stop, so the scan walks through repeat-dense stretches. The first masked calls (submit_variants.sh) counted them as
# failures, which ended the scan at transposon-dense stretches (sat+tel+te: 92,991 of 144,578 examined windows failed only because masked).
set -euxo pipefail
P=/moosefs/guarracino/HPRCv2/PHR_III; C=$P/flank5mb/check; M=$C/mask; W=$P/pggb_final33
IM=/gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg
[ $(wc -l < $W/keep18794.txt) -eq 18794 ]
declare -A EX=([masksattelskip]="sat,tel" [masksatelteskip]="sat,tel,te")
for v in masksattelskip masksatelteskip; do
  sbatch --parsable -p tux --mem=600G -J phr33$v -o $C/logs/phr33$v.%j.log $M/flank5mb_phr_call.sbatch \
    --paf-dir $P/flank5mb/xpF/pafset_allF001 --prefix hprcv2.1Mb.telo_500kb_trimmed.all-vs- --keep $W/keep18794.txt --sequences $W/keep18794.txt \
    --fai $P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz.fai --max 500000 --impg $IM --caller $M/find-multichr-regions-incremental.py \
    --extra "--mask $M/flanks500k.repmask.tsv.gz --mask-classes ${EX[$v]} --masked-window skip" --out $C/out/w500final33.$v.f773342
done
