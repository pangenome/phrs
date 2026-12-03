#!/bin/bash
# Final 500 kb PHR set for the revision: wfmash -F 0.01 on every target (2926910), 33 ends removed as targets and partners
# (the 28 of keep18799 + the 5 telomere+N duplicated ends), paper caller, PHR FASTA, pggb + odgi similarity on tux05,
# communities (graph_communities.sbatch). Every step waits for the previous one (afterok).
set -euxo pipefail
P=/moosefs/guarracino/HPRCv2/PHR_III; C=$P/flank5mb/check; W=$P/pggb_final33; mkdir -p $W/logs $W/comm_scripts
printf '%s\n' "HG01928#1#CM088988.1:171676088-172176087_chr6_qarm" "HG03874#2#CM089474.1:184379812-184879811_chr5_qarm" \
  "HG03942#1#CM088391.1:190873098-191373097_chr4_qarm" "HG03942#1#CM088399.1:7944-507943_chr19_parm" "NA19185#1#CM087728.1:133919266-134419265_chr10_qarm" > $W/remove5.txt
[ $(grep -cxFf $W/remove5.txt $C/keep18799.txt) -eq 5 ] || { echo "ERROR not all 5 in keep18799"; exit 1; }
grep -vxFf $W/remove5.txt $C/keep18799.txt > $W/keep18794.txt; cat $C/remove28.txt $W/remove5.txt > $W/remove33.txt
echo "keep $(wc -l < $W/keep18794.txt), remove $(sort -u $W/remove33.txt | wc -l)"
cp $W/../flank5mb/xpF/comm_final33.sbatch $W/
A=$(sbatch --parsable --dependency=afterok:2926910 -p tux --mem=600G -J phr500final33 -o $C/logs/phr500final33.%j.log $C/flank5mb_phr_call.sbatch \
  --paf-dir $P/flank5mb/xpF/pafset_allF001 --prefix hprcv2.1Mb.telo_500kb_trimmed.all-vs- --keep $W/keep18794.txt --sequences $W/keep18794.txt \
  --fai $P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz.fai --max 500000 --impg /gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg \
  --caller $C/find-multichr-regions-incremental.py --out $C/out/w500final33.f773342)
B=$(sbatch --parsable --dependency=afterok:$A -J phrfa33 -o $W/logs/phrfa.%j.log $P/pggb_clean28/extract_phr_fasta.sbatch \
  --calls $C/out/w500final33.f773342.calls.tsv --flanks $P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz --out $W/hprcv2.1Mb.telo_trimmed.p95.id95.final33.fa)
D=$(sbatch --parsable --dependency=afterok:$B -w tux05 -p tux -c 96 --mem=700G -J pggbfinal33 -D /scratch/guarracino -o $W/logs/pggb.%j.log $P/pggb_clean28/pggb_similarity.sbatch \
  --fasta $W/hprcv2.1Mb.telo_trimmed.p95.id95.final33.fa.gz --out /scratch/guarracino/pggb_final33/pggb --stage /scratch/guarracino/pggb_final33)
E=$(sbatch --parsable --dependency=afterok:$D -w tux05 -p tux -c 48 --mem=700G -t 2-00:00:00 -J commfinal33 -o $W/logs/comm.%j.log $W/comm_final33.sbatch \
  /scratch/guarracino/pggb_final33/pggb $W/hprcv2.1Mb.telo_trimmed.p95.id95.final33.fa.gz.fai $W/comm_scripts /scratch/guarracino/pggb_final33/communities)
echo "caller $A, fasta $B, pggb $D, communities $E"
