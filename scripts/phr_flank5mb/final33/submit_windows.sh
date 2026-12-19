#!/bin/bash
# Window-size sensitivity of the PHR call (Referee #5, L86-90) on the final flank set (18,794 flanks, wfmash -F 0.01 PAFs), same inputs,
# wrapper and caller as the final call and its variants (submit_variants.sh). Only --window and --step change (later caller arguments
# override the fixed 5 kb ones), plus --min-output-length for the 2.5 kb window, which cannot hold the fixed 3 kb projection (60% of the
# window, as 3 kb is of 5 kb). Identity 0.95, >= 2 chromosomes with >= 5 records and 4 failing windows to stop are kept.
# Two jobs at a time to spare moosefs (each copies 97 GB of PAFs to node /scratch): 10 and 20 kb wait for 2.5 and 50 kb.
set -euxo pipefail
P=/moosefs/guarracino/HPRCv2/PHR_III; C=$P/flank5mb/check; M=$C/mask; W=$P/pggb_final33
IM=/gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg
[ $(wc -l < $W/keep18794.txt) -eq 18794 ]
declare -A EX=([win2500]="--window 2500 --step 2500 --min-output-length 1500" [win10000]="--window 10000 --step 10000"
  [win20000]="--window 20000 --step 20000" [win50000]="--window 50000 --step 50000")
sub () { sbatch --parsable ${2:+--dependency=afterany:$2} -p tux --mem=600G -J phr33$1 -o $C/logs/phr33$1.%j.log $M/flank5mb_phr_call.sbatch \
    --paf-dir $P/flank5mb/xpF/pafset_allF001 --prefix hprcv2.1Mb.telo_500kb_trimmed.all-vs- --keep $W/keep18794.txt --sequences $W/keep18794.txt \
    --fai $P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz.fai --max 500000 --impg $IM --caller $M/find-multichr-regions-incremental.py \
    --extra "${EX[$1]}" --out $C/out/w500final33.$1.f773342; }
a=$(sub win2500); b=$(sub win50000); c=$(sub win10000 $a); d=$(sub win20000 $b)
echo "submitted win2500 $a, win50000 $b, win10000 $c (after $a), win20000 $d (after $b)"
