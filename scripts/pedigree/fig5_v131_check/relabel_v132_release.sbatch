#!/bin/bash
#SBATCH -J v132relabel -c 2 --mem=8G -t 2:00:00 --exclude=octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/logs/relabel_v132_release.%j.log
# Describe release_v1.3.2 as corrected from v1.3.1 (user 2026-12-16): label "patch1" -> "local_reassembly" in changes/*.tsv
# (columns source, source_detail) and in INFO/SRC of vcf/ and for_collaborators/ VCFs (header description too), drop the
# v1.3.1-patch1 rows of tables/*.tsv, install README.md, for_collaborators/MESSAGE.md and figures/2_quality.png from IN.
# Sequence, coordinates and records stay the same: checked by md5 of the VCF records without SRC, of changes rows without
# the label columns, and of the tables without the dropped rows. Old files are kept in v132_work/release_before_relabel.
# usage: sbatch relabel_v132_release.sbatch IN   (IN holds README.md, MESSAGE.md, 2_quality.png)
set -euxo pipefail
IN=$1; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; P=$D/release_v1.3.2; BK=$D/v132_work/release_before_relabel
B=/gnu/store/2vhd0r98x47gy8fcn4dnq7vq9ybnmm4w-bcftools-1.21/bin/bcftools; HT=/gnu/store/0p13ydr7lj09jvcc7z159nyhpv1mly6g-htslib-1.14/bin
log(){ echo "[$(date -Is)] $*"; }
cnt(){ awk -v p="$1" 'tolower($0) ~ p {n++} END {print n + 0}'; }  # lines matching p (lower case), 0 when none
[ -e $BK ] && { echo "ERROR $BK exists"; exit 1; }
for f in README.md MESSAGE.md 2_quality.png; do [ -s $IN/$f ] || { echo "ERROR missing $IN/$f"; exit 1; }; done
W=$(mktemp -d /tmp/v132relabel.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
log "start, release $P, input $IN, backup $BK, work $W"
mkdir -p $BK; cp -a $P/README.md $P/changes $P/tables $P/figures $P/vcf $P/for_collaborators $BK/; log "backup done: $(find $BK -type f | wc -l) files"
for f in changes.tsv changes.structural.tsv changes.summary.tsv; do
  O=$BK/changes/$f; N=$W/$f
  if [ $f = changes.summary.tsv ]; then c=2; awk -F'\t' 'BEGIN{OFS="\t"} $2=="patch1"{$2="local_reassembly"} 1' $O > $N
  else c=11,12; awk -F'\t' 'BEGIN{OFS="\t"} $11=="patch1"{$11="local_reassembly"; sub(/^patch1:/, "local_reassembly:", $12)} 1' $O > $N; fi
  [ "$(cut -f$c --complement $O | md5sum)" = "$(cut -f$c --complement $N | md5sum)" ] || { echo "ERROR $f other columns changed"; exit 1; }
  a=$(cut -f$c $O | cnt patch1); b=$(cut -f$c $N | cnt local_reassembly); n=$(cnt patch1 < $N)
  [ "$a" = "$b" ] && [ "$n" = 0 ] || { echo "ERROR $f relabel counts $a $b left $n"; exit 1; }
  log "$f: $(wc -l < $N) lines, $a rows relabelled, other columns identical"; cp $N $P/changes/$f
done
for f in qv.tsv assembly_summary.tsv qv_by_read_source.tsv; do
  O=$BK/tables/$f; awk -F'\t' '$3!="v1.3.1-patch1"' $O > $W/$f
  [ "$(grep -v -P '\tv1.3.1-patch1\t' $O | md5sum)" = "$(md5sum < $W/$f)" ] && [ "$(cnt patch1 < $W/$f)" = 0 ] || { echo "ERROR $f"; exit 1; }
  log "$f: $(wc -l < $O) -> $(wc -l < $W/$f) lines (v1.3.1-patch1 rows dropped)"; cp $W/$f $P/tables/$f
done
for O in $BK/vcf/*.vcf.gz $BK/for_collaborators/*.vcf.gz; do
  d=$(basename $(dirname $O)); f=$(basename $O); mkdir -p $W/$d; N=$W/$d/$f
  $B view -h $O | sed 's/Description="v1.3.2 correction rule or patch1"/Description="kind of change (local_reassembly = region reassembled from long reads, README)"/' > $W/h.txt
  $B query -f '%CHROM\t%POS\t%INFO/SRC\n' $O | awk -F'\t' 'BEGIN{OFS="\t"}{n=split($3,a,"+"); s=""; for(i=1;i<=n;i++){if(a[i]=="patch1")a[i]="local_reassembly"; s=s (i>1?"+":"") a[i]} print $1,$2,s}' | $HT/bgzip > $W/a.tsv.gz
  $HT/tabix -f -s1 -b2 -e2 $W/a.tsv.gz
  [ "$($B query -f '%CHROM\t%POS\n' $O | uniq -d | wc -l)" = 0 ] || { echo "ERROR duplicate positions in $O"; exit 1; }
  $B reheader -h $W/h.txt $O | $B annotate -a $W/a.tsv.gz -c CHROM,POS,INFO/SRC -Oz -o $N; $B index -f $N
  [ "$($B annotate -x INFO/SRC $O | grep -v '^#' | md5sum)" = "$($B annotate -x INFO/SRC $N | grep -v '^#' | md5sum)" ] || { echo "ERROR $f records changed"; exit 1; }
  a=$($B query -f '%INFO/SRC\n' $O | cnt patch1); b=$($B query -f '%INFO/SRC\n' $N | cnt local_reassembly); n=$($B view $N | cnt patch1)
  [ "$a" = "$b" ] && [ "$n" = 0 ] || { echo "ERROR $f relabel counts $a $b left $n"; exit 1; }
  log "$d/$f: $($B view -H $N | wc -l) records, $a relabelled, records without SRC identical"; cp $N $N.csi $P/$d/
done
cp $IN/README.md $P/README.md; cp $IN/MESSAGE.md $P/for_collaborators/MESSAGE.md; cp $IN/2_quality.png $P/figures/2_quality.png
for f in README.md for_collaborators/MESSAGE.md figures/2_quality.png; do b=$(basename $f); [ "$(md5sum < $P/$f)" = "$(md5sum < $IN/$b)" ] || { echo "ERROR copy $f"; exit 1; }; done
for f in $(find $P/changes $P/tables -type f) $P/README.md $P/for_collaborators/MESSAGE.md; do [ "$(cnt patch1 < $f)" = 0 ] || { echo "ERROR patch1 left in $f"; exit 1; }; done
for f in $P/vcf/*.vcf.gz $P/for_collaborators/*.vcf.gz; do b=$(basename $f); [ "$(md5sum < $f)" = "$(md5sum < $W/$(basename $(dirname $f))/$b)" ] || { echo "ERROR copy $f"; exit 1; }; done
log "DONE: no patch1 left in text, tables, changes and VCFs of $P"
