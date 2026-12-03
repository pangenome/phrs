#!/bin/bash
# Paper caller on the 15 candidate flanks: control with the paper PAFs (must reproduce w500all) and with the -F 0.01 PAFs (2926813).
# Each PAF is all-vs-one target, so a flank's windows read only its own target PAF.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/xpF; P=/moosefs/guarracino/HPRCv2/PHR_III; cd $D
mkdir -p cand15_set_paper cand15_set_F001
while read t; do b=$(echo "$t" | tr ':@#-' '____').paf.gz
  [ -s $P/all-vs-all.1Mb.p95/hprcv2.1Mb.telo_500kb_trimmed.all-vs-$b ] || { echo "ERROR missing paper PAF $b"; exit 1; }
  ln -sfn $P/all-vs-all.1Mb.p95/hprcv2.1Mb.telo_500kb_trimmed.all-vs-$b cand15_set_paper/$b; ln -sfn $D/cand15_F001/$b cand15_set_F001/$b
done < targets_cand15.txt
ls cand15_set_paper | wc -l
for v in paper F001; do
  sbatch --dependency=afterok:2926813 -p allnodes -c 8 --mem=32G -t 04:00:00 -J c15$v -o $P/flank5mb/check/logs/c15$v.%j.log $P/flank5mb/check/flank5mb_phr_call.sbatch \
    --paf-dir $D/cand15_set_$v --fai $P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz.fai --max 500000 --impg /gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg \
    --caller $P/flank5mb/check/find-multichr-regions-incremental.py --out $P/flank5mb/check/out/cand15_$v.f773342 --sequences $D/targets_cand15.txt
done
