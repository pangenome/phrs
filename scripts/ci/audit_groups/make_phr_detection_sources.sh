#!/bin/bash
# Source files of the audit group phr_detection (scripts/ci/audit_groups/phr_detection.py), copied or derived from octopus01 (read only).
# Writes data/audit_sources/phr_detection/ and its MANIFEST.tsv (file, origin, origin_md5, how). Run from this computer, one ssh per step.
set -euxo pipefail
R=/home/guarracino/git/phrs; D=$R/data/audit_sources/phr_detection; M=$R/scripts/ci/audit_groups/make_phr_detection_sources.py; mkdir -p $D
P=/moosefs/guarracino/HPRCv2/PHR_III; C=$P/flank5mb/check/out; K=$P/flank5mb/kmer/kfinal33/run; F5=$P/flank5mb/sat5mb/full5mb48
printf 'file\torigin\torigin_md5\thow\n' > $D/MANIFEST.tsv
row() { # row FILE "how" ORIGIN... : md5 of every origin on octopus01
  local f=$1 how=$2; shift 2; local md; md=$(ssh octopus01 md5sum "$@" | cut -c1-32 | paste -sd,); printf '%s\t%s\t%s\t%s\n' "$f" "$(printf 'octopus01:%s,' "$@" | sed 's/,$//')" "$md" "$how" >> $D/MANIFEST.tsv; }
# the final call table is the repository file data/all-vs-all.1Mb.p95.id95.len.final33.tsv (not copied: same bytes as on octopus01)
printf '%s\t%s\t%s\t%s\n' "data/all-vs-all.1Mb.p95.id95.len.final33.tsv (repository file, not copied)" "octopus01:$C/w500final33.f773342.calls.tsv" "$(ssh octopus01 md5sum $C/w500final33.f773342.calls.tsv | cut -c1-32)" "same bytes, md5 of the repository file $(md5sum $R/data/all-vs-all.1Mb.p95.id95.len.final33.tsv | cut -c1-32)" >> $D/MANIFEST.tsv
# copies
cp1() { local f=$1 o=$2; ssh octopus01 cat "$o" > $D/$f; row $f "copied" "$o"; }
cpx() { local f=$1 o=$2; ssh octopus01 cat "$o" | xz -9e > $D/$f.xz; row $f.xz "copied, xz -9e" "$o"; }
cp1 full5mb.vs_w500final33.txt $F5/full5mb.vs_w500final33.txt
cpx full5mb.vs_w500final33.tsv $F5/full5mb.vs_w500final33.tsv
cp1 kmer_call.arms.tsv $K/call.arms.tsv
for v in sattel satelte; do for t in arm.arm-leiden arm-upgma; do cp1 mask${v}skip.$t.communities.tsv $P/pggb_mask${v}skip/communities/$t.communities.tsv; done; done
cp1 final33.arm-upgma.communities.tsv $P/pggb_final33/communities/arm-upgma.communities.tsv
cp1 final33.arm.arm-leiden.communities.freq754.tsv $P/pggb_final33/communities/arm.arm-leiden.communities.freq754.tsv
cp1 masksatelteskip.seedfix.arm.arm-leiden.communities.tsv $P/pggb_masksatelteskip/communities_seedfix/arm.arm-leiden.communities.tsv
# filtered logs: the command line and the count line of every caller run, and the wfmash help line of -F
ssh octopus01 bash -s > $D/caller_runs.log <<'EOF'
L=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/check/logs
for f in phr500final33.2927016 phr33id097.2939005 phr33id099.2939006 phr33cnt3.2939007 phr33cnt10.2939008 phr33masksattelskip.2946500 phr33masksatelteskip.2946501; do
  echo "### $f.log"
  grep -E '^\+ python3 .*find-multichr-regions-incremental|^\[[0-9T:+-]+\] (calls: |host )' $L/$f.log | cut -c1-1500
done
EOF
row caller_runs.log "grep of the command line, host line and count line in the seven caller logs under $P/flank5mb/check/logs" $P/flank5mb/check/logs/phr500final33.2927016.log $P/flank5mb/check/logs/phr33id097.2939005.log $P/flank5mb/check/logs/phr33id099.2939006.log $P/flank5mb/check/logs/phr33cnt3.2939007.log $P/flank5mb/check/logs/phr33cnt10.2939008.log $P/flank5mb/check/logs/phr33masksattelskip.2946500.log $P/flank5mb/check/logs/phr33masksatelteskip.2946501.log
W=/moosefs/guarracino/pggb_wfmash023/wfmash/build/bin/wfmash
ssh octopus01 "$W --version 2>&1; $W --help 2>&1 | grep -F -e '--filter-freq'" > $D/wfmash_help.txt
row wfmash_help.txt "wfmash --version and the --filter-freq line of wfmash --help, run on octopus01" $W
# derived tables, one section of the python script per table
for s in variants:variants.calls.tsv cnt3_gained:cnt3_gained.tsv lost_windows:masksatelteskip_lost_windows.tsv sd_subset:chm13v2.0_SD.full.chr4_10_18.bed kmer_regions:kmer_regions.tsv yq_paf:HG002_1_chrY_qarm_5Mb.paf.tsv; do
  sec=${s%%:*}; f=${s##*:}; ssh octopus01 python3 - $sec < $M | xz -9e > $D/$f.xz
  case $sec in
    variants) o="$C/w500final33.f773342.calls.tsv $(for v in id097 id099 cnt3 cnt10 masksattelskip masksatelteskip; do echo $C/w500final33.$v.f773342.calls.tsv; done)";;
    cnt3_gained) o="$C/w500final33.f773342.calls.tsv $C/w500final33.cnt3.f773342.calls.tsv";;
    lost_windows) o="$C/w500final33.f773342.calls.tsv $C/w500final33.masksatelteskip.f773342.calls.tsv $C/w500final33.masksatelteskip.f773342.per_window.tsv";;
    sd_subset) o="$P/annotations/chm13_sd/chm13v2.0_SD.full.bed";;
    kmer_regions) o="$K/call.regions.tsv";;
    yq_paf) o="$P/flank5mb/sat5mb/paf_rev_F001/HG002_1_chrY_57430687_62430686_chrY_qarm.paf.gz";;
  esac
  row $f.xz "ssh octopus01 python3 - $sec < scripts/ci/audit_groups/make_phr_detection_sources.py | xz -9e" $o
done
cat $D/MANIFEST.tsv
