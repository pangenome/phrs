#!/bin/bash
# R1-M8: pggb + odgi similarity + communities for the repeat-masked calls (mask after alignment: sat+tel, sat+tel+te), exactly as
# the final set (submit_final33.sh): PHR FASTA from the masked calls (original, unmasked sequence of the masked-call regions),
# pggb_similarity.sbatch (pggb -p 95 -t 48, odgi similarity), comm_final33.sbatch (graph_communities.sbatch: arm/sequence Leiden,
# UPGMA, 1,000 seeds). pggb and communities run on the same node (node-local /scratch): sattel on tux06, satelte on tux07.
set -euxo pipefail
P=/moosefs/guarracino/HPRCv2/PHR_III; C=$P/flank5mb/check/out; F=$P/pggb_final33
for v in sattel:tux06 satelte:tux07; do n=${v%%:*}; node=${v##*:}; W=$P/pggb_mask$n; mkdir -p $W/logs
  cp -r $F/comm_scripts $F/comm_final33.sbatch $W/
  A=$(sbatch --parsable -p allnodes --exclude=octopus05,octopus06,octopus07 -J phrfa$n -o $W/logs/phrfa.%j.log $P/pggb_clean28/extract_phr_fasta.sbatch \
    --calls $C/w500final33.mask$n.f773342.calls.tsv --flanks $P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz --out $W/hprcv2.1Mb.telo_trimmed.p95.id95.final33.mask$n.fa)
  B=$(sbatch --parsable --dependency=afterok:$A -w $node -p tux -c 48 --mem=700G -J pggbmask$n -D /scratch/guarracino -o $W/logs/pggb.%j.log $P/pggb_clean28/pggb_similarity.sbatch \
    --fasta $W/hprcv2.1Mb.telo_trimmed.p95.id95.final33.mask$n.fa.gz --out /scratch/guarracino/pggb_mask$n/pggb --stage /scratch/guarracino/pggb_mask$n)
  E=$(sbatch --parsable --dependency=afterok:$B -w $node -p tux -c 48 --mem=700G -t 2-00:00:00 -J commmask$n -o $W/logs/comm.%j.log $W/comm_final33.sbatch \
    /scratch/guarracino/pggb_mask$n/pggb $W/hprcv2.1Mb.telo_trimmed.p95.id95.final33.mask$n.fa.gz.fai $W/comm_scripts /scratch/guarracino/pggb_mask$n/communities)
  echo "mask$n: fasta $A, pggb $B ($node), communities $E"
done
