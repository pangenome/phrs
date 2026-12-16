#!/bin/bash
#SBATCH -J sra887 -c 4 --mem=16G -t 2-00:00:00 --exclude=octopus05,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/data/mouse_T2T/redownload_SRR12376887.%j.log
# Replace the damaged SRR12376887_2.fastq.gz (Input/output error on a full read, 2026-12-16; Pjotr mail 2026-12-14), user OK 2026-12-16.
# prefetch the run from NCBI SRA, vdb-validate, then one fastq-dump --split-spot -Z pass (mates interleaved, same defline as the files on
# moosefs): mate 1 records are only hashed (md5 of the text, never stored), mate 2 records are gzipped to node scratch. Checks: mate 1 = the
# intact SRR12376887_1.fastq.gz on moosefs (md5 of the decompressed text), equal record counts, then mate 2 is copied over the damaged file
# and read back whole (md5 of the decompressed text). First version (job 2994557) stored both mates and needed more scratch than octopus05 had.
set -euxo pipefail
H=/moosefs/guarracino/HPRCv2/data/mouse_T2T/hic; R=SRR12376887; SRA=/gnu/store/sjzg68akxlirqmm9vmmhrfvxnvdx7fa7-sra-tools-2.10.6/bin; log(){ echo "[$(date -Is)] $*"; }
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/sra887.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
log "start on $(hostname), work $W, scratch free $(df -h --output=avail /scratch | tail -1)"
[ $(df --output=avail -B1G /scratch | tail -1) -ge 170 ] || { echo "ERROR less than 170 GB free in /scratch (SRA about 100 GB + mate 2 57 GB)"; exit 1; }
o1=$(zcat $H/${R}_1.fastq.gz | md5sum | cut -c1-32); log "intact _1 on moosefs: decompressed md5 $o1"
cd $W; $SRA/prefetch --max-size 200G -O $W $R; S=$(find $W -name "$R.sra"); log "prefetch done: $S $(stat -c %s $S) bytes"
$SRA/vdb-validate $S; log "vdb-validate passed"
set +e; $SRA/fastq-dump --split-spot -Z $S 2> $W/dump.log | awk '{ r = int((NR - 1) / 4); if (r % 2 == 0) print > "/dev/fd/3"; else print }' 3> >(tee >(wc -l > $W/m1.lines) | md5sum | cut -c1-32 > $W/m1.md5) | tee >(wc -l > $W/m2.lines) | gzip -6 > $W/${R}_2.fastq.gz; s=("${PIPESTATUS[@]}"); set -e
[ "${s[*]}" = "0 0 0 0" ] || { echo "ERROR fastq-dump pipe exit status ${s[*]}: $(tail -3 $W/dump.log)"; exit 1; }
sleep 10; cat $W/dump.log; n1=$(cat $W/m1.md5); n2=$(zcat $W/${R}_2.fastq.gz | md5sum | cut -c1-32)
log "mate 1: md5 $n1, $(cat $W/m1.lines) lines; mate 2: md5 $n2, $(cat $W/m2.lines) lines, gz $(stat -c %s $W/${R}_2.fastq.gz) bytes"
[ "$n1" = "$o1" ] || { echo "ERROR regenerated mate 1 differs from the intact _1 (md5 $n1 vs $o1): _2 not replaced"; exit 1; }
[ "$(cat $W/m1.lines)" = "$(cat $W/m2.lines)" ] || { echo "ERROR mate 1 and mate 2 line counts differ"; exit 1; }
cp $W/${R}_2.fastq.gz $H/${R}_2.fastq.gz; c=$(zcat $H/${R}_2.fastq.gz | md5sum | cut -c1-32)
[ "$c" = "$n2" ] || { echo "ERROR copy of _2 on moosefs reads back $c, expected $n2"; exit 1; }
log "DONE: $H/${R}_2.fastq.gz replaced, $(stat -c %s $H/${R}_2.fastq.gz) bytes, read back whole, decompressed md5 $c"
