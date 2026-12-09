#!/bin/bash
# Octopus chain for the satellite-masked mouse rerun (user approval 2026-12-09):
# RepeatMasker mask -> masked PHR call/pggb -> contact tables (satellite bins dropped) on the original and on the masked PHRs,
# plus a fresh unmasked control call (replaces 2978684, whose script had the missing /moosefs gfaffix path).
set -euxo pipefail
M=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T; S=$M/satmask; B=$S/bin; X=--exclude=octopus05,octopus06,octopus07
SIM0=$M/pggb_1Mb/mouse_1Mb_combined.paf.11fba48.e3aa42b.smooth.final.similarity.tsv.gz; FAI0=$M/subtelo_1Mb/mouse.telo_trimmed.p95.id95.fa.gz.fai
for d in mask control_v2 masked contact_sat_origphr contact_sat_maskedphr; do [ ! -e $S/$d ] || { echo "ERROR $S/$d exists"; exit 1; }; done
jm=$(sbatch --parsable $X $B/mask.sbatch); echo "mask $jm"
jc=$(sbatch --parsable $X $B/call.sbatch $M/subtelo_1Mb/mouse_subtelo_1Mb_trimmed.fa.gz $S/control_v2 $B/find-multichr-regions-incremental.py); echo "control call $jc"
jk=$(sbatch --parsable $X --dependency=afterok:$jm $B/call.sbatch $S/mask/mouse_subtelo_1Mb_trimmed.satmasked.fa.gz $S/masked $B/find-multichr-regions-incremental.py); echo "masked call $jk"
j1=$(sbatch --parsable $X --dependency=afterok:$jm $B/contact.sbatch $S/mask/sat.chrom.bed $FAI0 $SIM0 $S/contact_sat_origphr); echo "contact sat, original PHRs $j1"
j2=$(sbatch --parsable $X --dependency=afterok:$jk $B/contact.sbatch $S/mask/sat.chrom.bed $S/masked/mouse.telo_trimmed.p95.id95.fa.gz.fai $S/masked/similarity.tsv.gz $S/contact_sat_maskedphr); echo "contact sat, masked PHRs $j2"
