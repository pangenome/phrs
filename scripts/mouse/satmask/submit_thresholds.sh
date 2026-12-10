#!/bin/bash
# Sensitivity of the satellite bin filter (coordinator request 2026-12-09): contact tables at --min-sat-frac 0.25 and 0.9,
# on the original PHRs now and on the masked PHRs after the masked call 2981800. New output dirs only.
set -euxo pipefail
M=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T; S=$M/satmask; B=$S/bin
SIM0=$M/pggb_1Mb/mouse_1Mb_combined.paf.11fba48.e3aa42b.smooth.final.similarity.tsv.gz; FAI0=$M/subtelo_1Mb/mouse.telo_trimmed.p95.id95.fa.gz.fai
for f in 025 090; do for v in origphr maskedphr_v2; do [ ! -e $S/contact_sat${f}_$v ] || { echo "ERROR $S/contact_sat${f}_$v exists"; exit 1; }; done; done
for f in 0.25 0.9; do t=$(printf "%03.0f" $(echo "$f*100" | bc))
  j=$(sbatch --parsable --export=ALL,MINSAT=$f $B/contact.sbatch $S/mask/sat.chrom.bed $FAI0 $SIM0 $S/contact_sat${t}_origphr); echo "contact $f original PHRs $j"
  j=$(sbatch --parsable --export=ALL,MINSAT=$f --dependency=afterok:2981800 $B/contact.sbatch $S/mask/sat.chrom.bed $S/masked_v2/mouse.telo_trimmed.p95.id95.fa.gz.fai $S/masked_v2/similarity.tsv.gz $S/contact_sat${t}_maskedphr_v2); echo "contact $f masked PHRs $j"
done
