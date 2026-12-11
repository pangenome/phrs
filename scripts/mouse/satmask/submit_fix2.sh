#!/bin/bash
# Resubmit both PHR calls after the combined-PAF fix in call.sbatch (B6 mappings were lost: control_v3, masked_v2 and the
# contact runs on masked_v2 are invalid and kept only as a record), and the contact runs on the new masked PHRs at 0.25/0.5/0.9.
# Regression first: the masked call starts only after the control call succeeds; the control must reproduce the published similarity.
set -euxo pipefail
M=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T; S=$M/satmask; B=$S/bin
for d in control_v4 masked_v3 contact_sat025_maskedphr_v3 contact_sat050_maskedphr_v3 contact_sat090_maskedphr_v3; do [ ! -e $S/$d ] || { echo "ERROR $S/$d exists"; exit 1; }; done
jc=$(sbatch --parsable $B/call.sbatch $M/subtelo_1Mb/mouse_subtelo_1Mb_trimmed.fa.gz $S/control_v4 $B/find-multichr-regions-incremental.py); echo "control call $jc"
jk=$(sbatch --parsable --dependency=afterok:$jc $B/call.sbatch $S/mask/mouse_subtelo_1Mb_trimmed.satmasked.fa.gz $S/masked_v3 $B/find-multichr-regions-incremental.py); echo "masked call $jk"
for f in 0.25 0.5 0.9; do t=$(printf "%03.0f" $(echo "$f*100" | bc))
  j=$(sbatch --parsable --export=ALL,MINSAT=$f --dependency=afterok:$jk $B/contact.sbatch $S/mask/sat.chrom.bed $S/masked_v3/mouse.telo_trimmed.p95.id95.fa.gz.fai $S/masked_v3/similarity.tsv.gz $S/contact_sat${t}_maskedphr_v3); echo "contact $f masked PHRs $j"
done
