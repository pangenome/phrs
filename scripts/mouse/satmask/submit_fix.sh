#!/bin/bash
# Resubmit the PHR calls after the pggb failure of 2979401 (no /usr/bin/time on octopus02, fixed in call.sbatch).
# The pending 2981713 (masked call) and 2981715 (its contact run) carry the old call.sbatch: new output dirs avoid any collision with them.
# Regression first: the masked call starts only after the unmasked control call succeeds (afterok), and after the mask (2981711).
set -euxo pipefail
M=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T; S=$M/satmask; B=$S/bin
for d in control_v3 masked_v2 contact_sat_maskedphr_v2; do [ ! -e $S/$d ] || { echo "ERROR $S/$d exists"; exit 1; }; done
jc=$(sbatch --parsable $B/call.sbatch $M/subtelo_1Mb/mouse_subtelo_1Mb_trimmed.fa.gz $S/control_v3 $B/find-multichr-regions-incremental.py); echo "control call $jc"
jk=$(sbatch --parsable --dependency=afterok:2981711:$jc $B/call.sbatch $S/mask/mouse_subtelo_1Mb_trimmed.satmasked.fa.gz $S/masked_v2 $B/find-multichr-regions-incremental.py); echo "masked call $jk"
j2=$(sbatch --parsable --dependency=afterok:$jk $B/contact.sbatch $S/mask/sat.chrom.bed $S/masked_v2/mouse.telo_trimmed.p95.id95.fa.gz.fai $S/masked_v2/similarity.tsv.gz $S/contact_sat_maskedphr_v2); echo "contact sat, masked PHRs $j2"
