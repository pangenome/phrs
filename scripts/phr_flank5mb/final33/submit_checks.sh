#!/bin/bash
# Two checks of the final PHR call (same inputs and program as submit_variants.sh): id090 = windows accepted from 90% identity (the alignments start from wfmash mappings with -p 95),
# no130 = without the 130 kept flanks with a place that no ONT read spans with 5 kb on each side (data/audit_sources/phr_checks/kept_unspanned.tsv, scripts/phr-detection/unspanned_flanks.py).
# usage: submit_checks.sh DIR (with flank5mb_phr_call.sbatch and kept_unspanned.tsv)
set -euxo pipefail
D=$1; P=/moosefs/guarracino/HPRCv2/PHR_III; C=$P/flank5mb/check; IM=/gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg; A=$P/pggb_final33/keep18794.txt; [ $(wc -l < $A) -eq 18794 ]
key='function key(s, a) {split(s, a, ":"); return a[1] "\t" substr(s, length(s) - 3, 1)}'  # sequence and arm: the 5 Mb and the 500 kb flanks have different coordinates
awk -F'\t' "$key"' NR == FNR {if (FNR > 1) d[key($1)]; next} !(key($1) in d)' $D/kept_unspanned.tsv $A > $D/keep18664.txt; [ $(wc -l < $D/keep18664.txt) -eq 18664 ]
for v in id090 no130; do
  K=$A; EX="--min-identity 0.90"; [ $v = id090 ] || { K=$D/keep18664.txt; EX=""; }; [ ! -e $C/out/w500final33.$v.f773342.calls.tsv ]
  sbatch --parsable -p tux -c 48 --mem=300G -J phr33$v -o $C/logs/phr33$v.%j.log $D/flank5mb_phr_call.sbatch --paf-dir $P/flank5mb/xpF/pafset_allF001 --prefix hprcv2.1Mb.telo_500kb_trimmed.all-vs- \
    --keep $K --sequences $K --fai $P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz.fai --max 500000 --impg $IM --caller $C/mask/find-multichr-regions-incremental.py --extra "$EX" --out $C/out/w500final33.$v.f773342
done
