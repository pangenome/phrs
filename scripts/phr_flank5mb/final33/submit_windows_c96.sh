#!/bin/bash
# Same window-size calls as submit_windows.sh, on whole tux nodes (96 CPUs, 80 caller threads instead of 40), one job per node, for the
# four windows (2.5, 10, 20 and 50 kb); outputs carry the suffix c96 so they do not overwrite the 48-CPU runs.
set -euxo pipefail
P=/moosefs/guarracino/HPRCv2/PHR_III; C=$P/flank5mb/check; M=$C/mask; W=$P/pggb_final33
IM=/gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg
[ $(wc -l < $W/keep18794.txt) -eq 18794 ]
# win2500len3000: 2.5 kb windows with the minimum output length of the final call (3,000 bp), to separate the two parameters of win2500
declare -A EX=([win2500len3000]="--window 2500 --step 2500" [win2500]="--window 2500 --step 2500 --min-output-length 1500" [win10000]="--window 10000 --step 10000" [win20000]="--window 20000 --step 20000" [win50000]="--window 50000 --step 50000")
declare -A NODE=([win2500len3000]=tux07 [win2500]=tux07 [win10000]=tux08 [win20000]=tux09 [win50000]=tux06)
for v in ${V:-win2500 win10000 win20000 win50000}; do
  sbatch --parsable -p tux -c 96 --exclusive -w ${NODE[$v]} --mem=600G -J phr33${v}c96 -o $C/logs/phr33${v}c96.%j.log $M/flank5mb_phr_call.sbatch \
    --paf-dir $P/flank5mb/xpF/pafset_allF001 --prefix hprcv2.1Mb.telo_500kb_trimmed.all-vs- --keep $W/keep18794.txt --sequences $W/keep18794.txt \
    --fai $P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz.fai --max 500000 --impg $IM --caller $M/find-multichr-regions-incremental.py \
    --extra "${EX[$v]}" --out $C/out/w500final33.${v}c96.f773342
done
