#!/bin/bash
#SBATCH -J redump887 -c 6 --mem=16G -t 2-00:00:00 -w octopus09
#SBATCH -o /moosefs/guarracino/HPRCv2/data/mouse_T2T/redump_SRR12376887_pairs.%j.log
# Regenerate both mates of SRR12376887 (mouse Hi-C) from the SRA file prefetched and vdb-validated by job 2994560, kept in octopus09 node scratch.
# Reason: SRR12376887_2.fastq.gz on moosefs is damaged; the moosefs _1 holds the same 679,735,837 records as SRA (job 2994601) but in a different
# order (2 read numbers out of order), so a new _2 only pairs with a new _1. Both new mates go to a NEW directory on moosefs; the originals are
# not touched (user OK 2026-12-18). Checks: vdb-validate, md5 of each decompressed mate against job 2994560 (mate 1 e3b05287..., mate 2 b032ef38...),
# equal line counts (2,718,943,348), then copy and read back whole.
set -euxo pipefail
R=SRR12376887; S=/scratch/guarracino/tmp/phrs/sra887diag/$R/$R.sra; OUT=/moosefs/guarracino/HPRCv2/data/mouse_T2T/hic/sra_redump_2026-12-18
SRA=/gnu/store/sjzg68akxlirqmm9vmmhrfvxnvdx7fa7-sra-tools-2.10.6/bin; E1=e3b052878a437e35a7d25aa29697cbc4; E2=b032ef3851df5770458dc0a178166c3a; EL=2718943348
log(){ echo "[$(date -Is)] $*"; }
W=$(mktemp -d /scratch/guarracino/tmp/phrs/redump887.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
log "start on $(hostname), input $S ($(stat -c %s $S) bytes), work $W, out $OUT, scratch free $(df -h --output=avail /scratch | tail -1)"
[ $(df --output=avail -B1G /scratch | tail -1) -ge 130 ] || { echo "ERROR less than 130 GB free in /scratch (two gz mates about 115 GB)"; exit 1; }
[ ! -e $OUT ] || { echo "ERROR $OUT exists, not overwriting"; exit 1; }
$SRA/vdb-validate $S; log "vdb-validate passed"
set +e; $SRA/fastq-dump --split-spot -Z $S 2> $W/dump.log | awk '{ r = int((NR - 1) / 4); if (r % 2 == 0) print > "/dev/fd/3"; else print }' 3> >(tee >(wc -l > $W/m1.lines) >(md5sum | cut -c1-32 > $W/m1.md5) | gzip -6 > $W/${R}_1.fastq.gz) | tee >(wc -l > $W/m2.lines) >(md5sum | cut -c1-32 > $W/m2.md5) | gzip -6 > $W/${R}_2.fastq.gz; s=("${PIPESTATUS[@]}"); set -e
[ "${s[*]}" = "0 0 0 0" ] || { echo "ERROR fastq-dump pipe exit status ${s[*]}: $(tail -3 $W/dump.log)"; exit 1; }
sleep 30; cat $W/dump.log
log "mate 1: md5 $(cat $W/m1.md5), $(cat $W/m1.lines) lines, gz $(stat -c %s $W/${R}_1.fastq.gz) bytes; mate 2: md5 $(cat $W/m2.md5), $(cat $W/m2.lines) lines, gz $(stat -c %s $W/${R}_2.fastq.gz) bytes"
[ "$(cat $W/m1.md5)" = $E1 ] && [ "$(cat $W/m2.md5)" = $E2 ] || { echo "ERROR md5 differs from job 2994560 (expected $E1 / $E2)"; exit 1; }
[ "$(cat $W/m1.lines)" = $EL ] && [ "$(cat $W/m2.lines)" = $EL ] || { echo "ERROR line counts differ from $EL"; exit 1; }
for m in 1 2; do c=$(zcat $W/${R}_$m.fastq.gz | md5sum | cut -c1-32); [ "$c" = "$(cat $W/m$m.md5)" ] || { echo "ERROR scratch gz of mate $m reads back $c"; exit 1; }; done; log "scratch gz read back OK"
mkdir $OUT
for m in 1 2; do cp $W/${R}_$m.fastq.gz $OUT/; c=$(zcat $OUT/${R}_$m.fastq.gz | md5sum | cut -c1-32); [ "$c" = "$(cat $W/m$m.md5)" ] || { echo "ERROR moosefs copy of mate $m reads back $c"; exit 1; }; log "mate $m on moosefs: $(stat -c %s $OUT/${R}_$m.fastq.gz) bytes, decompressed md5 $c"; done
(cd $OUT; md5sum ${R}_1.fastq.gz ${R}_2.fastq.gz > md5sums.gz.txt; printf "%s  %s\n" $(cat $W/m1.md5) ${R}_1.fastq $(cat $W/m2.md5) ${R}_2.fastq > md5sums.decompressed.txt)
log "DONE: $OUT"
