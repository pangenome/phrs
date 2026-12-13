#!/bin/bash
# CPU post-processing of one short_gpu.sh job: per haplotype (both in parallel) index, flagstat, samtools stats and MAPQ counts of the
# primary records (the three at the same time), then copy the CRAM to illumina/cram with md5 read back. Removes the scratch dir at the end.
# usage: bash short_post.sh SM SOURCE SCRATCH_DIR   (started by short_gpu.sh; CPU pinned to 64-95,192-255)
set -euxo pipefail
I=${ILL:-illumina}; A=${ASM:-norm_v131}; LP=${LOGP:-}; CC=${CPUSET:-64-95,192-255}  # v1.3.2 re-alignment: ILL=illumina_v132 ASM=v132_work/norm LOGP=v132. CPUSET=96-191
export REF_PATH=/nonexistent/%s
SM=$1; SRC=$2; W=$3; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
log () { echo "[$(date -Is)] $*"; }; TS="taskset -c $CC"; log "start post $SM $SRC $W"
post () {
  H=$1; R=$D/$I/ref/$SM#$H.decoy.fa; O=$I/cram/$SM#$H.$SRC.cram; X=$W/h$H
  [ -s $X.cram ] || { echo "ERROR no $X.cram"; return 1; }; [ -e $O ] && { echo "ERROR $O exists"; return 1; }
  [ -s $X.cram.crai ] || $TS $S index -@ 8 $X.cram
  $TS $S flagstat -@ 4 --input-fmt-option reference=$R $X.cram > $X.flagstat.txt & a=$!
  $TS $S stats -@ 4 --reference $R $X.cram | grep ^SN | cut -f2- > $X.stats_summary.txt & b=$!
  $TS $S view -@ 4 --reference $R -F 0x900 $X.cram | awk '{q = $5 >= 60 ? "60" : $5 >= 50 ? "50-59" : $5 >= 20 ? "20-49" : $5 >= 1 ? "1-19" : "0"; n[q]++} END {for (k in n) print k "\t" n[k]}' | sort > $X.mapq.txt & c=$!
  wait $a; wait $b; wait $c
  log "hap $H flagstat:"; cat $X.flagstat.txt; grep -E "raw total sequences|bases mapped \(cigar\)|average length|error rate|insert size average|reads duplicated" $X.stats_summary.txt
  log "hap $H primary records by MAPQ:"; cat $X.mapq.txt; head -12 $X.dupmetrics.txt
  $S view -H $X.cram | grep -m1 "^@SQ" | grep -q "UR:$D/$I/ref/$SM#$H.decoy.fa" || { echo "ERROR $X.cram was not aligned to $D/$I/ref/$SM#$H.decoy.fa"; return 1; }
  cp $X.cram $O.part; m1=$(md5sum < $X.cram | cut -c1-32); m2=$(md5sum < $O.part | cut -c1-32); [ "$m1" = "$m2" ] || { echo "ERROR md5 $O"; return 1; }
  cp $X.cram.crai $O.crai; mv $O.part $O; for f in flagstat dupmetrics mapq stats_summary; do cp $X.$f.txt ${O%.cram}.$f.txt; done
  log "DONE $SM hap $H $SRC -> $O ($(stat -c %s $O) bytes, md5 $m1)"
}
P=""; for H in ${HAPS:-1 2}; do post $H > $W/post$H.log 2>&1 & P="$P $!"; done  # HAPS: see short_gpu.sh
e=0; for p in $P; do wait $p || e=1; done; for H in ${HAPS:-1 2}; do cat $W/post$H.log; done
[ $e = 0 ] || { echo "ERROR post $SM $SRC, scratch kept: $W"; exit 1; }
rm -r $W; log "DONE $SM $SRC"
