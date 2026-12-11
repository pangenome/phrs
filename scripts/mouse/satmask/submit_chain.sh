#!/bin/bash
# Octopus chain for the satellite-masked mouse rerun, without guix shell (user decision 2026-12-09, see satmask_env.sh).
# Regression first: gate (published distance matrix and contact tables) and contact_nomask (seqlevel_masked.py with the empty mask
# must reproduce the published tables). The masked call and both masked contact runs start only if both pass (afterok).
# RepeatMasker runs meanwhile (annotation only). control_v2 (job 2979401, running) gets its step 8 from dist.sbatch afterwards.
set -euxo pipefail
M=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T; S=$M/satmask; B=$S/bin
SIM0=$M/pggb_1Mb/mouse_1Mb_combined.paf.11fba48.e3aa42b.smooth.final.similarity.tsv.gz; FAI0=$M/subtelo_1Mb/mouse.telo_trimmed.p95.id95.fa.gz.fai
for d in masked contact_sat_origphr contact_sat_maskedphr; do [ ! -e $S/$d ] || { echo "ERROR $S/$d exists"; exit 1; }; done
[ ! -e $S/mask/mouse_subtelo_1Mb_trimmed.satmasked.fa.gz ] || { echo "ERROR mask result exists"; exit 1; }
jg=$(sbatch --parsable --export=ALL,REPO=$S/published $B/gate.sbatch); echo "gate $jg"
jn=$(sbatch --parsable $B/contact.sbatch $S/empty.bed $FAI0 $SIM0 $S/contact_nomask $S/published/data); echo "contact_nomask $jn"
jm=$(sbatch --parsable $B/mask.sbatch); echo "mask $jm"
jd=$(sbatch --parsable --dependency=afterany:2979401 $B/dist.sbatch $S/control_v2); echo "control_v2 step 8 $jd"
jk=$(sbatch --parsable --dependency=afterok:$jm:$jg:$jn $B/call.sbatch $S/mask/mouse_subtelo_1Mb_trimmed.satmasked.fa.gz $S/masked $B/find-multichr-regions-incremental.py); echo "masked call $jk"
j1=$(sbatch --parsable --dependency=afterok:$jm:$jg:$jn $B/contact.sbatch $S/mask/sat.chrom.bed $FAI0 $SIM0 $S/contact_sat_origphr); echo "contact sat, original PHRs $j1"
j2=$(sbatch --parsable --dependency=afterok:$jk $B/contact.sbatch $S/mask/sat.chrom.bed $S/masked/mouse.telo_trimmed.p95.id95.fa.gz.fai $S/masked/similarity.tsv.gz $S/contact_sat_maskedphr); echo "contact sat, masked PHRs $j2"
