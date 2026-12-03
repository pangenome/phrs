#!/bin/bash
# wfmash -F 0.01 on every 500 kb target (paper call otherwise, same split settings as 2925217); targets already run (419 X/Y p, pilot 40, cand 15) are linked, not rerun.
# Then the paper caller on the full -F 0.01 PAF set (all 18,827 flanks), to compare with w500all flank by flank.
set -euxo pipefail
P=/moosefs/guarracino/HPRCv2/PHR_III; D=$P/flank5mb/xpF; cd $D
F=$P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz
for d in pilot40_F001 cand15_F001; do for f in $d/*.paf.gz; do [ -e paf_F001/$(basename $f) ] || ln -s $D/$f paf_F001/$(basename $f); done; done
cut -f1 $F.fai | while read t; do b=$(echo "$t" | tr ':@#-' '____'); [ -s paf_F001/$b.paf.gz ] || echo "$t"; done > targets_rest.txt
echo "targets done $(ls paf_F001/*.paf.gz | wc -l), to run $(wc -l < targets_rest.txt), total $(wc -l < $F.fai)"
A=$(sbatch --parsable -J allF -c 16 -p allnodes -t 02:00:00 --exclude=octopus05,octopus06,octopus07 --array=1-$(wc -l < targets_rest.txt)%20 ../flank5mb_wfmash_split.sbatch --flanks $F --targets targets_rest.txt --parts 4 --parallel 4 --out-dir paf_F001 --extra "-F 0.01")
echo "wfmash array $A"
mkdir -p pafset_allF001
n=0; for f in $P/all-vs-all.1Mb.p95/*.paf.gz; do b=$(basename $f); t=${b#hprcv2.1Mb.telo_500kb_trimmed.all-vs-}; ln -sfn $D/paf_F001/$t pafset_allF001/$b; n=$((n + 1)); done; echo "linked $n"
sbatch --dependency=afterok:$A -p tux --mem=600G -J phr500allF -o $P/flank5mb/check/logs/phr500allF.%j.log $P/flank5mb/check/flank5mb_phr_call.sbatch \
  --paf-dir $D/pafset_allF001 --fai $F.fai --max 500000 --impg /gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg \
  --caller $P/flank5mb/check/find-multichr-regions-incremental.py --out $P/flank5mb/check/out/w500allF001.f773342
