#!/bin/bash
# Long reads of one person and one group to the person's diploid (HG002 Q100: winnowmap2 to the whole diploid). Groups (long_runs_all.tsv):
# hifi_blood, hifi_cell, ont_duplex, ont_q27, ont_as, ont_r9, kept apart (blood vs cell line, R10 vs R9). All runs of the group are
# streamed (fastq-dump of the local .sra) into one winnowmap 2.03 call (one index build): HiFi -x map-pb, ONT -x map-ont, plus
# -W SM.rep15.txt -Y -L --eqx -I 10g (whole diploid in one index part, so MAPQ sees both haplotypes). Read group ID = group.
# winnowmap pinned to the CORES list (long_worker.sh: 96-191, and 64-95,192-255 after the GPU jobs; it runs about 3 threads per -t and
# used about 180 cores at -t 64 unpinned). samtools sort, CRAM, md5 read back. usage: [LREF=DIR LMAP=DIR] bash long_map.sh SM GROUP THREADS CORES   (lambda01; v1.3.2 fix: LREF=fix/longref LMAP=fix/longmap)
# out: longmap/SM.GROUP.cram (+crai) and .flagstat.txt .mapq.txt .stats_summary.txt
set -euxo pipefail
export REF_PATH=/nonexistent/%s  # CRAM decoding uses only the given reference, never the EBI server
[ $# -eq 4 ] || { echo "usage: long_map.sh SM GROUP THREADS CORES"; exit 1; }
SM=$1; G=$2; T=$3; CORES=$4; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; F=/gnu/store/sjzg68akxlirqmm9vmmhrfvxnvdx7fa7-sra-tools-2.10.6/bin/fastq-dump
WM="apptainer exec -B /moosefs,/scratch,/mnt/nvme3n1 $D/containers/winnowmap_2.03.sif"; LR=${LREF:-longref}; LM=${LMAP:-longmap}; R=$LR/$SM.dip.fa; O=$LM/$SM.$G.cram
[ -e $O ] && { echo "ERROR $O exists"; exit 1; }; [ -s $LR/$SM.rep15.txt ] || { echo "ERROR no $LR/$SM.rep15.txt"; exit 1; }
X=$([ ${G%%_*} = hifi ] && echo map-pb || echo map-ont); RUNS=$(awk -F'\t' -v s=$SM -v g=$G '$2 == s && $3 == g {print $4}' scripts_tmp/long_runs_all.tsv)
[ -n "$RUNS" ] || { echo "ERROR no run for $SM $G"; exit 1; }; for p in $RUNS; do [ -s $p ] || { echo "ERROR missing $p"; exit 1; }; done
mkdir -p $LM; W=$(mktemp -d /scratch/$USER/tmp/phrs/longmap.$SM.$G.XXXX); log () { echo "[$(date -Is)] $*"; }
log "start $SM $G on $(hostname), reference $R, out $O, $T threads, -x $X, runs: $(echo $RUNS | tr '\n' ' '), $($WM winnowmap --version), scratch $(df -h --output=avail /scratch | tail -1) free"
for p in $RUNS; do $F -Z $p 2>> $W/dump.log; done | taskset -c $CORES $WM winnowmap -t $T -W $LR/$SM.rep15.txt -ax $X -Y -L --eqx -I 10g -R "@RG\tID:$G\tSM:$SM\tLB:$G" $R /dev/stdin 2> $W/wm.log \
  | $S sort -@ 8 -m 4G -T $W/sort -O cram --reference $R -o $W/out.cram -
cat $W/dump.log; grep -E "Real time|Version|ERROR" $W/wm.log | tail -3; $S index -@ $T $W/out.cram; log "aligned and sorted"
$S flagstat -@ $T --input-fmt-option reference=$R $W/out.cram > $W/flagstat.txt; cat $W/flagstat.txt
$S stats -@ $T --reference $R $W/out.cram | grep ^SN | cut -f2- > $W/stats_summary.txt; grep -E "raw total sequences|bases mapped \(cigar\)|average length|error rate" $W/stats_summary.txt
$S view -@ $T --reference $R -F 0x904 $W/out.cram | awk '{q = $5 >= 60 ? "60" : $5 >= 20 ? "20-59" : $5 >= 1 ? "1-19" : "0"; n[q]++} END {for (k in n) print k "\t" n[k]}' | sort > $W/mapq.txt
log "primary mapped records by MAPQ:"; cat $W/mapq.txt
cp $W/out.cram $O.part; a=$(md5sum < $W/out.cram | cut -c1-32); [ "$a" = "$(md5sum < $O.part | cut -c1-32)" ] || { echo "ERROR md5 $O"; exit 1; }
cp $W/out.cram.crai $O.crai; mv $O.part $O; for f in flagstat mapq stats_summary; do cp $W/$f.txt ${O%.cram}.$f.txt; done
rm -r $W; log "DONE $SM $G -> $O ($(stat -c %s $O) bytes, md5 $a)"
