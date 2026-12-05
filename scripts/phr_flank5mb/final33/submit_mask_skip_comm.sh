#!/bin/bash
# R1-M8 communities for the repeat-masked calls with masked windows skipped (submit_mask_skip.sh, --masked-window skip):
# (1) mash: flanks hard-masked with N for the same classes (masked_phr_fasta.sbatch), PHRs of the masked call, mash_communities.sbatch;
# (2) pggb: PHR FASTA of the masked call with the original sequence (extract_phr_fasta.sbatch), pggb_similarity.sbatch and
# comm_final33.sbatch on the same node (node-local /scratch), as the final set (submit_final33.sh).
set -euxo pipefail
P=/moosefs/guarracino/HPRCv2/PHR_III; C=$P/flank5mb/check/out; F=$P/pggb_final33; K=$P/flank5mb/kmer; FL=$P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz
MK=$P/flank5mb/check/mask/flanks500k.repmask.tsv.gz; EXF=$P/pggb_clean28/extract_phr_fasta.sbatch
for v in sattelskip:sat,tel:tux06 satelteskip:sat,tel,te:tux07; do IFS=: read n cl node <<< "$v"; W=$P/pggb_mask$n; mkdir -p $W/logs
  CALLS=$C/w500final33.mask$n.f773342.calls.tsv; [ -s $CALLS ]
  A=$(sbatch --parsable -o $K/logs/maskphrfa.%j.log $P/flank5mb/check/mask/masked_phr_fasta.sbatch $FL $MK $cl $CALLS $EXF $K/masked/phr.final33.mask$n.fa)
  M=$(sbatch --parsable --dependency=afterok:$A --exclude=octopus05,octopus06,octopus07 $K/mash_communities.sbatch $K/masked/phr.final33.mask$n.fa.gz $K/comm_final33_mask$n 1000 -)
  cp -r $F/comm_scripts $F/comm_final33.sbatch $W/
  B=$(sbatch --parsable -p allnodes --exclude=octopus05,octopus06,octopus07 -J phrfa$n -o $W/logs/phrfa.%j.log $EXF \
    --calls $CALLS --flanks $FL --out $W/hprcv2.1Mb.telo_trimmed.p95.id95.final33.mask$n.fa)
  G=$(sbatch --parsable --dependency=afterok:$B -w $node -p tux -c 48 --mem=700G -J pggbmask$n -D /scratch/guarracino -o $W/logs/pggb.%j.log $P/pggb_clean28/pggb_similarity.sbatch \
    --fasta $W/hprcv2.1Mb.telo_trimmed.p95.id95.final33.mask$n.fa.gz --out /scratch/guarracino/pggb_mask$n/pggb --stage /scratch/guarracino/pggb_mask$n)
  E=$(sbatch --parsable --dependency=afterok:$G -w $node -p tux -c 48 --mem=700G -t 2-00:00:00 -J commmask$n -o $W/logs/comm.%j.log $W/comm_final33.sbatch \
    /scratch/guarracino/pggb_mask$n/pggb $W/hprcv2.1Mb.telo_trimmed.p95.id95.final33.mask$n.fa.gz.fai $W/comm_scripts /scratch/guarracino/pggb_mask$n/communities)
  echo "mask$n: masked fasta $A -> mash $M; fasta $B -> pggb $G ($node) -> communities $E"
done
