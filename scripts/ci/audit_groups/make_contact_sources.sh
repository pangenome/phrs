#!/bin/bash
# Copies the compact final-set sources of the audit group contact from octopus01 (read only: tar, md5sum, grep) into
# /home/guarracino/git/phrs/data/audit_sources/contact/ and writes MANIFEST.tsv (file, origin, origin_md5, how).
# Final set: simulation chain FIN (simhic_final33, final calls w500final33.f773342, 754-seed partition), unique-bin runs 2955263 and 2955264,
# partial Mantel run armcov5 (2026-12-07), matched-duplication runs matched_sd/final33 (CHM13 2973464, HG002 2994622 of 2026-12-18).
# Repository files that the group reads in place get a MANIFEST row with the md5 of their cluster original.
# usage: bash make_contact_sources.sh   (rerun: overwrites the copies)
set -euxo pipefail
H=octopus01; B=/moosefs/guarracino/HPRCv2/PHR_III; S33=$B/simhic_final33; R=/home/guarracino/git/phrs
O=$R/data/audit_sources/contact; mkdir -p $O; M=$O/MANIFEST.tsv
printf 'file\torigin\torigin_md5\thow\n' > $M
log () { echo "[$(date '+%F %T %Z')] $*"; }
fetch () {  # fetch REMOTE_DIR LOCAL_SUBDIR FILE...   (xz -9e when the copy exceeds 100 kB)
  local d=$1 l=$2; shift 2; mkdir -p $O/$l
  ssh $H "cd $d && md5sum $*" > $O/$l/.md5.tmp
  ssh $H "cd $d && tar chf - $*" | tar xf - -C $O/$l
  for f in "$@"; do
    local m=$(grep -F " $f" $O/$l/.md5.tmp | cut -c1-32); [ "$(md5sum < $O/$l/$f | cut -c1-32)" = "$m" ] || { echo "ERROR md5 differs for $f"; exit 1; }
    local how=copied; local g=$f; if [ $(stat -c %s $O/$l/$f) -gt 100000 ]; then xz -9e -f $O/$l/$f; how="copied, then xz -9e"; g=$f.xz; fi
    printf '%s\t%s\t%s\t%s\n' "$l/$g" "$H:$d/$f" "$m" "$how" >> $M; log "copied $d/$f -> $l ($(stat -c %s $O/$l/$g) bytes)"
  done
  rm $O/$l/.md5.tmp
}
derive () {  # derive LOCAL_FILE ORIGIN HOW REMOTE_COMMAND   (output of the read-only command, md5 of the output as origin_md5)
  local f=$1 o=$2 how=$3; shift 3; mkdir -p $(dirname $O/$f); ssh $H "$*" > $O/$f; printf '%s\t%s\t%s\t%s\n' "$f" "$o" "$(md5sum < $O/$f | cut -c1-32)" "$how" >> $M; log "derived $f ($(wc -c < $O/$f) bytes): $how"
}
repo () {  # repo REPO_FILE CLUSTER_FILE   (a repository file read in place: the md5 of the cluster original must equal the md5 of the repository file)
  local a=$(md5sum < $R/$1 | cut -c1-32) b=$(ssh $H "md5sum < $2" | cut -c1-32)
  [ "$a" = "$b" ] || { echo "ERROR $1 differs from $2"; exit 1; }
  printf '%s\t%s\t%s\t%s\n' "$1" "$H:$2" "$b" "repository file read in place, md5 equal to the cluster file" >> $M; log "repository file $1 equals $2"
}
log "start"
# 1. HG002 end set of the final run
fetch $S33 final33 hg002_phr.bed
# 2. numbers_files of the final run (job 2955265): inputs of scripts/hic/similarity_contact_numbers.py
N=$S33/numbers_files
fetch $N/sim_hic_null numbers_files/sim_hic_null hg002_null_pk40.misassign.tsv realistic/null_wprof_pk40.rates_by_mapq.tsv realistic/hg002_hic_whole.real_rates.tsv \
  calib/hg002_hic_wprof.summary.tsv calib/chm13_hic_wprof.summary.tsv calib/hg002_porec_mq1_wprof.summary.tsv calib/hg002_cifi_mq1.summary.tsv \
  corrected_res/hg002_hic_wprof.50000.global_test.tsv corrected_res/hg002_hic_wprof.20000.global_test.tsv corrected_res/chm13_hic_wprof.50000.global_test.tsv corrected_res/chm13_hic_wprof.20000.global_test.tsv \
  corrected_res/hg002_porec_wprof.50000.global_test.tsv corrected_res/hg002_porec_wprof.20000.global_test.tsv corrected_res/hg002_porec_mq0_wprof.50000.global_test.tsv corrected_res/hg002_porec_mq0_wprof.20000.global_test.tsv \
  corrected_res/hg002_cifi_mq0.50000.global_test.tsv corrected_res/hg002_cifi_mq0.20000.global_test.tsv \
  rebalance/hg002_mapq2_default.50000.global_test.tsv rebalance/chm13_mapq2_madmax0.50000.global_test.tsv
fetch $N/similarity_contact_sources numbers_files/similarity_contact_sources mapq_filter_counts.txt errrate/errrate6_hg002_m1.rates.tsv \
  global_test/null_hic_hg002_clean_50000.global_test.tsv global_test/null_hic_hg002_realistic_50000.global_test.tsv global_test/null_hic_chm13_clean_50000.global_test.tsv \
  global_test/null_hic_chm13_realistic_50000.global_test.tsv global_test/null_porec_realistic_mq1_50000.global_test.tsv
# 3. unique bins (jobs 2955263 and 2955264)
fetch $S33/uniqbins5 uniqbins5 mantel.t0.05.unique.tsv mantel.t0.05.allsame.tsv hg002.t0.05.HG002_HiC.regions.tsv chm13.t0.05.CHM13_HiC.regions.tsv hg002.t0.01.HG002_HiC.regions.tsv chm13.t0.01.CHM13_HiC.regions.tsv
derive uniqbins5/uniqbins.2955263.lines.txt "$H:$S33/logs/uniqbins.2955263.log" "grep -a of the lines that give the regression of the all-bins matrices against the published ones and the arms that keep a unique bin" \
  "grep -a -E '^\[20.*(regression vs|arms with unique bp)' $S33/logs/uniqbins.2955263.log | sed -e 's#/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/##g'"
# 4. partial Mantel of the final set (run armcov5)
fetch $S33/armcov5 armcov5 armcov_rep.inter.txt armcov_rep.inter.tsv
fetch $S33/armcov5 armcov5 chm13.armcov_rep.tsv hg002.armcov_rep.tsv  # arm covariates of the run (they select the arms)
fetch $S33/analysis/community_based/50000bp armcov5 chm13_contact_matrix.tsv hg002_contact_matrix.tsv hg002_porec_contact_matrix.tsv hg002_cifi_contact_matrix.tsv  # the 50 kb arm contact matrices of the run (symbolic links, copied through them)
fetch $B/pggb_final33/cascade armcov5 arm_dist_matrix.tsv
# 5. matched duplication control of the final set
MS=$B/matched_sd/final33
fetch $MS/in matched_sd chm13_c0.25.pairs.tsv; fetch $MS/in_hg002 matched_sd hg002_c0.25.pairs.tsv
fetch $MS/out/matched_only matched_sd/chm13 chm13_c0.25_hic_20000.summary.tsv chm13_c0.25_hic_50000.summary.tsv
fetch $MS/out_hg002/matched_only matched_sd/hg002 hg002_c0.25_porec_20000.summary.tsv hg002_c0.25_porec_50000.summary.tsv hg002_c0.25_cifi_20000.summary.tsv hg002_c0.25_cifi_50000.summary.tsv \
  hg002_c0.25_hic_20000.summary.tsv hg002_c0.25_hic_50000.summary.tsv
# 6. repository files read in place, with the md5 of their cluster originals
for k in HG002_porec HG002_hic HG002_cifi CHM13_hic; do repo data/final33/human_${k}_20000bp_seqlevel.tsv $B/pggb_final33/cascade/seqlevel/${k}_20000bp_seqlevel.tsv; done
repo paper_prep/_brainstorming/final33_contact/armcov/armcov_rep.inter.txt $S33/armcov5/armcov_rep.inter.txt
repo paper_prep/_brainstorming/matched_sd_control/final33/chm13_msd_cen_c0.25.pairs.tsv $MS/in/chm13_c0.25.pairs.tsv
repo data/all-vs-all.1Mb.p95.id95.len.final33.tsv $B/flank5mb/check/out/w500final33.f773342.calls.tsv
repo data/chm13v2.0_cytobands_allchrs.bed $S33/armcov_scripts/chm13v2.0_cytobands_allchrs.bed
repo scripts/hic/contact_controls_r3m3.py $S33/armcov_scripts/contact_controls_r3m3.py
log "done"; wc -l $M
