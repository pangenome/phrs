#!/bin/bash
# Short reads of one person and one source to ONE released v1.3.1 haplotype, all-to-one (HG002 Q100, Hansen et al. Cell 2026):
# reference illumina/ref/SM#H.decoy.fa (make_short_ref.sh). bwa mem 0.7.17-r1188 default parameters (+ read group, LB = source),
# samtools fixmate -m, sort, merge of the runs, markdup -s (duplicates marked, kept), CRAM. Sources kept apart (short_runs_all.tsv:
# illumina_cell, illumina_blood, element_cell) so blood and cell-line support can be told apart per base.
# Illumina: .sra streamed with fastq-dump --split-spot (interleaved, bwa mem -p). Element: submitted FASTQ, R1/R2 per part.
# bwa pinned to cores 192-255 (lambda01 budget, long reads use 128-191).
# usage: bash short_map.sh SM H SOURCE THREADS   (lambda01; THREADS for bwa, sort uses 4 more)
# out: illumina/cram/SM#H.SOURCE.cram (+crai) and .flagstat.txt .markdup.txt .mapq.txt .stats_summary.txt
set -euxo pipefail
export REF_PATH=/nonexistent/%s  # CRAM decoding uses only the given reference, never the EBI server
SM=$1; H=$2; SRC=$3; T=$4; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; B=$HOME/.guix-profile/bin/bwa
F=/gnu/store/sjzg68akxlirqmm9vmmhrfvxnvdx7fa7-sra-tools-2.10.6/bin/fastq-dump; R=illumina/ref/$SM#$H.decoy.fa; O=illumina/cram/$SM#$H.$SRC.cram
[ -e $O ] && { echo "ERROR $O exists"; exit 1; }; [ -s $R.sa ] || { echo "ERROR no bwa index $R"; exit 1; }
mkdir -p illumina/cram /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/shortmap.$SM.$H.$SRC.XXXX)
log () { echo "[$(date -Is)] $*"; }
log "start $SM hap $H $SRC on $(hostname), bwa -t $T, $($B 2>&1 | grep Version), samtools $($S --version | head -1), scratch $W ($(df -h --output=avail /scratch | tail -1) free)"
P=""
while IFS=$'\t' read -r run sm src; do
  [ "$sm" = "$SM" ] && [ "$src" = "$SRC" ] || continue; RG="@RG\tID:$run\tSM:$SM\tPL:$([ $SRC = element_cell ] && echo ELEMENT || echo ILLUMINA)\tLB:$SRC"
  if [ $SRC = element_cell ]; then
    for r1 in short/element/$run/*_R1.part_*.fastq.gz; do
      r2=${r1/_R1./_R2.}; [ -s $r2 ] || { echo "ERROR no mate file $r2"; exit 1; }; k=$run.$(basename $r1 .fastq.gz)
      log "bwa $r1 + $r2"; taskset -c 192-255 $B mem -t $T -R "$RG" $R $r1 $r2 2> $W/$k.bwa.log | $S fixmate -m -@ 2 - - | $S sort -@ 4 -m 2G -T $W/$k.sort -o $W/$k.bam -
      grep -E "Processed|Real time" $W/$k.bwa.log | tail -2; P="$P $W/$k.bam"; done
  else
    log "bwa $run (sra)"; $F -Z --split-spot short/sra/$run.sra 2> $W/$run.dump.log | taskset -c 192-255 $B mem -p -t $T -R "$RG" $R - 2> $W/$run.bwa.log \
      | $S fixmate -m -@ 2 - - | $S sort -@ 4 -m 2G -T $W/$run.sort -o $W/$run.bam -
    cat $W/$run.dump.log; grep -E "Processed|Real time" $W/$run.bwa.log | tail -2; P="$P $W/$run.bam"
  fi; log "$run aligned"
done < scripts_tmp/short_runs_all.tsv
[ -n "$P" ] || { echo "ERROR no run for $SM $SRC"; exit 1; }
$S merge -@ $T -o $W/merged.bam $P; rm $P; $S markdup -@ $T -s -f $W/markdup.txt $W/merged.bam $W/md.bam 2> $W/markdup.err; rm $W/merged.bam; cat $W/markdup.txt
$S view -@ $T -T $R -C -o $W/out.cram $W/md.bam; rm $W/md.bam; $S index -@ $T $W/out.cram
$S flagstat -@ $T --input-fmt-option reference=$R $W/out.cram > $W/flagstat.txt; cat $W/flagstat.txt
$S stats -@ $T --reference $R $W/out.cram | grep ^SN | cut -f2- > $W/stats_summary.txt; grep -E "raw total sequences|bases mapped \(cigar\)|average length|error rate|insert size average" $W/stats_summary.txt
$S view -@ $T --reference $R -F 0x900 $W/out.cram | awk '{q = $5 >= 60 ? "60" : $5 >= 50 ? "50-59" : $5 >= 20 ? "20-49" : $5 >= 1 ? "1-19" : "0"; n[q]++} END {for (k in n) print k "\t" n[k]}' | sort > $W/mapq.txt
log "primary records by MAPQ:"; cat $W/mapq.txt
cp $W/out.cram $O.part; a=$(md5sum < $W/out.cram | cut -c1-32); b=$(md5sum < $O.part | cut -c1-32); [ "$a" = "$b" ] || { echo "ERROR md5 $O"; exit 1; }
cp $W/out.cram.crai $O.crai; mv $O.part $O; for f in flagstat markdup mapq stats_summary; do cp $W/$f.txt ${O%.cram}.$f.txt; done
rm -r $W; log "DONE $SM hap $H $SRC -> $O ($(stat -c %s $O) bytes, md5 $a)"
