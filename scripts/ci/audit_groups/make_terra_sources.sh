#!/usr/bin/env bash
# Compact sources of the audit group terra (paper section on the TERRA promoter, letter Referee #1 Major point 3).
# Reads the cluster read-only (cat, md5sum) and writes /home/guarracino/git/phrs/data/audit_sources/terra/:
#   tiers.final.tsv, numbers.final.tsv   copies of final33_reruns/report/ (README step 8, job 2985195)
#   keep18794.txt.xz                     the 18,794 final window names (README step 3, call w500final33.f773342)
#   ed5_arm_curves.tsv.xz                per arm and distance bin the paralogous/allelic ratio of final/divergence/telomere_end_curves.json
#                                        (36.8 MB, sha256 024b404d... as recorded in submission/source_data/README.md for ED6)
#   MANIFEST.tsv                         file, origin, origin_md5, how
# usage: bash make_terra_sources.sh
set -euxo pipefail
O=/home/guarracino/git/phrs/data/audit_sources/terra
R=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns
K=/moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/keep18794.txt
J=$R/final/divergence/telomere_end_curves.json
log () { echo "[$(date '+%F %T %Z')] $*"; }
mkdir -p $O
printf 'file\torigin\torigin_md5\thow\n' > $O/MANIFEST.tsv
md5 () { ssh octopus01 "md5sum $1" | cut -d' ' -f1; }
for f in tiers.final.tsv numbers.final.tsv; do
  log "copy $R/report/$f"
  ssh octopus01 "cat $R/report/$f" > $O/$f
  [ "$(md5sum < $O/$f | cut -d' ' -f1)" = "$(md5 $R/report/$f)" ] || { log "ERROR md5 differs for $f"; exit 1; }
  printf '%s\toctopus01:%s\t%s\tcopied\n' $f $R/report/$f "$(md5 $R/report/$f)" >> $O/MANIFEST.tsv
done
log "compress $K"
ssh octopus01 "cat $K" | tee >(md5sum | cut -d' ' -f1 > /tmp/claude-1000/s/774553570830/scratchpad/audit/terra/keep.md5) | xz -9e > $O/keep18794.txt.xz
[ "$(cat /tmp/claude-1000/s/774553570830/scratchpad/audit/terra/keep.md5)" = "$(md5 $K)" ] || { log "ERROR md5 differs for keep18794.txt"; exit 1; }
printf 'keep18794.txt.xz\toctopus01:%s\t%s\txz -9e of the file\n' $K "$(md5 $K)" >> $O/MANIFEST.tsv
log "derive per-arm curves from $J"
ssh octopus01 "cat $J" | python3 /home/guarracino/git/phrs/scripts/ci/audit_groups/make_terra_sources.py | xz -9e > $O/ed5_arm_curves.tsv.xz
printf 'ed5_arm_curves.tsv.xz\toctopus01:%s\t%s\tcolumns arm, from_kb, to_kb, ratio of d["arms"][arm] bins with a ratio (python3 json, xz -9e), the input of paper_prep/figures/ed6_telomere_profile/figure_ed6_telomere_profile.py panels a and c\n' $J "$(md5 $J)" >> $O/MANIFEST.tsv
# the three output tables of the TERRA run (job 2994597) are read in place from scripts/ci/: prove they are the cluster files
T=/moosefs/guarracino/HPRCv2/PHR_III/terra_final33/out
for pair in terra_tip_summary.tsv:terra.summary.tsv terra_tip_tss.tsv:terra.tip_tss.tsv terra_alignability.tsv:alignability.tsv; do
  mine=/home/guarracino/git/phrs/scripts/ci/${pair%%:*}; theirs=$T/${pair##*:}
  [ "$(md5sum < $mine | cut -d' ' -f1)" = "$(md5 $theirs)" ] || { log "ERROR $mine differs from $theirs"; exit 1; }
  printf '%s\toctopus01:%s\t%s\tnot copied: scripts/ci/%s is read in place and has the same md5 as the origin (job 2994597, terra_tip.sbatch, final set)\n' ${pair%%:*} $theirs "$(md5 $theirs)" ${pair%%:*} >> $O/MANIFEST.tsv
done
ls -la $O
log "done"
