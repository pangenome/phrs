#!/bin/bash
# Compact copies of the cluster tables read by scripts/ci/audit_groups/phr_checks.py, in data/audit_sources/phr_checks/ with MANIFEST.tsv.
# Every table is read from octopus01 (read only: cat, cut, awk, grep, md5sum), cut to the columns that the audit uses and compressed with xz -9e.
# usage: bash scripts/ci/audit_groups/make_phr_checks_sources.sh
set -euxo pipefail
H=octopus01; C=/moosefs/guarracino/HPRCv2/PHR_III; R=/home/guarracino/git/phrs; O=$R/data/audit_sources/phr_checks; mkdir -p $O
M=$O/MANIFEST.tsv; [ -s $M ] || printf 'file\torigin\torigin_md5\thow\n' > $M  # a file already listed in the manifest is not fetched again (delete its line to refetch)
log() { echo "[$(date '+%F %T %Z')] $*"; }
# fetch NAME ORIGIN [REMOTE_FILTER]: copy ORIGIN (or its filtered text) to $O/NAME(.xz) and record it in the manifest
fetch() {
  local name=$1 origin=$2 filt=${3:-cat}; local md5 how
  if awk -F'\t' -v a="$name" -v b="$name.xz" '$1 == a || $1 == b {f = 1} END {exit !f}' $M; then log "$name: already fetched"; return; fi
  md5=$(ssh $H "md5sum $origin" | cut -d' ' -f1)
  ssh $H "$filt $origin" > $O/$name
  if [ $(stat -c %s $O/$name) -gt 100000 ]; then xz -9e -f $O/$name; name=$name.xz; fi
  [ "$filt" = cat ] && how=copied || how="$filt $origin"
  printf '%s\t%s:%s\t%s\t%s\n' "$name" $H "$origin" "$md5" "$how" >> $M
  log "$name: $(stat -c %s $O/$name) bytes, origin md5 $md5"
}
OUT=$C/flank5mb/check/out; K=$C/flank5mb/kmer; F5=$C/flank5mb/sat5mb/full5mb48
# mash screen of the flanks against the 25 CHM13 sequences (mash_screen_summary.py wrote this table before its last step failed on the cluster Python)
fetch mscreen.flanks.tsv $C/final33_reruns/mash_screen/summary/mscreen.flanks.tsv
fetch mscreen.log $C/final33_reruns/mash_screen/summary/mscreen.log
# alignment-free PHR call of the final set (kfinal33), one row per flank, and its per-arm table
fetch kmer_call.tsv $K/kfinal33/run/call.tsv
fetch kmer_call.arms.tsv $K/kfinal33/run/call.arms.tsv
# mash distances between the 46 CHM13 flanks
fetch chm13_arms.dist.tsv $C/final33_reruns/mash_chm13_arms/chm13_arms.dist.tsv
fetch chm13_arms.names.txt $C/final33_reruns/mash_chm13_arms/names.txt
# calls of the sensitivity variants on the final flanks (seq, arm, self_chr, region_start, region_end)
for v in id097 id099 cnt3 cnt10 masksattelskip masksatelteskip; do fetch calls.$v.tsv $OUT/w500final33.$v.f773342.calls.tsv "cut -f1-5"; done
# the wfmash test on the 419 X and Y p-arm targets: calls with the default filter (all) and with -F 0.01 on those targets (xpF001)
for v in all xpF001; do fetch calls.w500$v.tsv $OUT/w500$v.f773342.calls.tsv "cut -f1-5"; done
# 5 Mb calls of the final flanks against the 500 kb call (m8_numbers.txt and full5mb.vs_w500final33.txt are the logs that print the numbers)
fetch full5mb.vs_w500final33.tsv $F5/full5mb.vs_w500final33.tsv
fetch full5mb.vs_w500final33.txt $F5/full5mb.vs_w500final33.txt
fetch full5mb.m8_numbers.txt $F5/m8_numbers.txt
# communities of the mash distances (unmasked final PHRs, masked with satellites and telomeric repeats, and with transposable elements as well) and of the pggb graphs of the masked PHRs
for v in final33 final33_masksattelskip final33_masksatelteskip; do for f in arm.arm-leiden.communities.tsv arm-upgma.communities.tsv arm.dist_matrix.tsv; do fetch mashcomm.$v.$f $K/comm_$v/$f; done; done
for v in sattelskip satelteskip; do for f in arm.arm-leiden.communities.tsv arm-upgma.communities.tsv arm.dist_matrix.tsv; do fetch pggbcomm.mask$v.$f $C/pggb_mask$v/communities/$f; done; done
# CHM13 segmental duplications (SEDEF, 21 MB): the rows between 4q, 10q, 10p and 18p that known_system_recovery.py reads (both chromosomes in 4, 10, 18), plus the header
SD=$C/annotations/chm13_sd/chm13v2.0_SD.full.bed
if ! awk -F'\t' '$1 == "chm13v2.0_SD.full.4_10_18.bed.xz" {f = 1} END {exit !f}' $M; then
md5=$(ssh $H "md5sum $SD" | cut -d' ' -f1); ssh $H "cat $SD" | awk -F'\t' '/^#/ || ($1 ~ /^chr(4|10|18)$/ && $10 ~ /^chr(4|10|18)$/)' | xz -9e > $O/chm13v2.0_SD.full.4_10_18.bed.xz
printf 'chm13v2.0_SD.full.4_10_18.bed.xz\t%s:%s\t%s\t%s\n' $H $SD $md5 "awk keeps the header and the rows with chromosome 1 and chromosome 2 both in chr4, chr10, chr18" >> $M
fi
# windows of the repeat-masked call (sat, tel, te, masked windows skipped): flank, distance from the telomere, pass flag
fetch masksatelteskip.per_window.tsv $OUT/w500final33.masksatelteskip.f773342.per_window.tsv "cut -f1,6,11"
# per-arm detection power (spike-in grid): 40 targets of 17p, their natural PHR in the final call, and the call of the same 40 flanks on the unmodified alignments
PW=$C/flank5mb/power
fetch power17p.spike.insert.tsv $PW/grid/chr17_p_after_phr_20000_0.99/spike.insert.tsv "cut -f1-5"
fetch power17p.targets.txt $PW/grid/chr17_p_after_phr_20000_0.99/spike.targets.txt
fetch power17p.base_call.tsv $PW/base17p/call.calls.tsv "cut -f1-5"
# calls of the 17p after_phr conditions in which the grid finds the insert in the most haplotypes (the "found" column of data/hprcv2.detection_power_grid.tsv at its 17p maximum)
for c in 5000_0.99 50000_0.97 50000_0.99; do fetch power17p.call.$c.tsv $PW/grid/chr17_p_after_phr_$c/call.calls.tsv "cut -f1-5"; done
# windows added by the 5 Mb call on the Yq flanks: per-window rows of the 48 chunk calls restricted to chrY q arms (flank, distance from the telomere, chromosomes with >= 5 alignments, pass flag)
YQ=$O/full5mb.yq.per_window.tsv
if ! awk -F'\t' '$1 == "full5mb.yq.per_window.tsv.xz" {f = 1} END {exit !f}' $M; then
  { printf 'seq\tdist_from_telomere\tn_chrs\tchrs_involved\tpasses_threshold\n'
    for k in $(seq 0 47); do ssh $H "grep -h '_chrY_qarm' $F5/calls/k$k.per_window.tsv | cut -f1,6,7,9,11"; done; } > $YQ
  xz -9e -f $YQ
  printf 'full5mb.yq.per_window.tsv.xz\t%s:%s/calls/k0..k47.per_window.tsv\t%s\t%s\n' $H $F5 "md5 of each chunk file in full5mb.chunks.md5" "grep of the Yq flanks, columns 1,6,7,9,11 (one pass over the 48 chunk files)" >> $M
  ssh $H "md5sum $F5/calls/k*.per_window.tsv" > $O/full5mb.chunks.md5
  printf 'full5mb.chunks.md5\t%s:%s/calls/k*.per_window.tsv\t-\t%s\n' $H $F5 "md5sum listing of the 48 chunk files that full5mb.yq.per_window.tsv.xz was cut from" >> $M
fi
# Ambrosini et al. 2007, Additional data file 3 (Master Duplicon Table), parsed by scripts/ci/ambrosini_s3_parse.py from the PDF that the user downloaded (Genome Biol 8:R151 supplement)
PDF=$HOME/Downloads/gb-2007-8-7-r151-S3.pdf
if ! awk -F'\t' '$1 == "ambrosini_s3.tsv.xz" {f = 1} END {exit !f}' $M; then
  T=$(mktemp -d); pdftotext -bbox $PDF $T/s3.html
  python3 $R/scripts/ci/ambrosini_s3_parse.py $T/s3.html $O/ambrosini_s3.tsv > $O/ambrosini_s3.parse.log
  xz -9e -f $O/ambrosini_s3.tsv; rm -r $T
  printf 'ambrosini_s3.tsv.xz\tlocal:%s\t%s\t%s\n' $PDF $(md5sum $PDF | cut -d' ' -f1) "pdftotext -bbox, then scripts/ci/ambrosini_s3_parse.py (log in ambrosini_s3.parse.log)" >> $M
  printf 'ambrosini_s3.parse.log\tlocal:%s\t-\t%s\n' $O/ambrosini_s3.tsv.xz "output of scripts/ci/ambrosini_s3_parse.py (module and row counts)" >> $M
fi
# T2T labels of the three scaffolding chimeras (HPRC release table, read by the user on 2026-11-25 and recorded in notes/memory.md); the other 30 excluded ends are in scripts/phr-detection/flank_joins_read_check.tsv
if ! awk -F'\t' '$1 == "chimera_t2t_labels.txt" {f = 1} END {exit !f}' $M; then
  grep -o "HG03521#2 chr3 T2T scaffold ([^)]*), NA18982#1 chr18 T2T scaffold ([^)]*), HG02922#1 contig not T2T" $R/notes/memory.md | head -1 > $O/chimera_t2t_labels.txt
  printf 'chimera_t2t_labels.txt\tlocal:%s/notes/memory.md\t%s\t%s\n' $R $(md5sum $R/notes/memory.md | cut -d' ' -f1) "grep -o of the sentence on the HPRC T2T labels of the chimeras" >> $M
fi
# partners of the added Yq windows: wfmash records of the 101 Yq flanks against 5 Mb p-arm flanks, grouped by partner chromosome and 5 kb bin (make_phr_checks_sources.yqpaf.sh runs on the host)
if ! awk -F'\t' '$1 == "full5mb.yq_partners.tsv.xz" {f = 1} END {exit !f}' $M; then
  ssh $H bash -s < $R/scripts/ci/audit_groups/make_phr_checks_sources.yqpaf.sh > $O/full5mb.yq_partners.tsv
  ssh $H "cd $C/flank5mb/sat5mb/paf_rev_F001_fixed && md5sum *chrY_qarm.paf.gz" > $O/full5mb.yq_partners.paf.md5
  printf 'full5mb.yq_partners.paf.md5\t%s:%s/flank5mb/sat5mb/paf_rev_F001_fixed/*chrY_qarm.paf.gz\t-\t%s\n' $H $C "md5sum listing of the 101 PAFs that full5mb.yq_partners.tsv.xz was cut from" >> $M
  xz -9e -f $O/full5mb.yq_partners.tsv
  printf 'full5mb.yq_partners.tsv.xz\t%s:%s/flank5mb/sat5mb/paf_rev_F001_fixed/*chrY_qarm.paf.gz\tmd5 of each of the 101 PAFs in full5mb.yq_partners.paf.md5\t%s\n' $H $C "awk of make_phr_checks_sources.yqpaf.sh over the 101 PAFs" >> $M
fi
log "done: $(ls $O | wc -l) files, $(du -sk $O | cut -f1) kB"
