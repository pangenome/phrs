#!/bin/bash
#SBATCH -J sra887 -c 4 --mem=16G -t 2-00:00:00 --exclude=octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/data/mouse_T2T/redownload_SRR12376887.%j.log
# Replace the damaged SRR12376887_2.fastq.gz (Input/output error on a full read, 2026-12-16; Pjotr mail 2026-12-14), user OK 2026-12-16.
# prefetch the run from NCBI SRA, fastq-dump --split-files --gzip (same defline as the files on moosefs). Check: the regenerated _1 has the
# same decompressed content (md5) as the intact _1 on moosefs; _1 and _2 have the same number of records. Then the new _2 is copied over the
# damaged file and read back whole (md5 of the decompressed content = the regenerated one).
set -euxo pipefail
H=/moosefs/guarracino/HPRCv2/data/mouse_T2T/hic; R=SRR12376887; SRA=/gnu/store/sjzg68akxlirqmm9vmmhrfvxnvdx7fa7-sra-tools-2.10.6/bin; log(){ echo "[$(date -Is)] $*"; }
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/sra887.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
log "start on $(hostname), work $W, scratch free $(df -h --output=avail /scratch | tail -1), sra-tools $($SRA/fastq-dump --version | grep -o '[0-9.]*' | head -1)"
cd $W; $SRA/prefetch --max-size 200G -O $W $R; S=$(find $W -name "$R.sra"); log "prefetch done: $S $(stat -c %s $S) bytes"
$SRA/vdb-validate $S; log "vdb-validate passed"
$SRA/fastq-dump --split-files --gzip -O $W $S; log "fastq-dump done: $(ls -la $W/*.fastq.gz | awk '{print $5, $9}' | tr '\n' ' ')"
m(){ zcat $1 | tee >(wc -l > $1.lines) | md5sum | cut -c1-32; }
n1=$(m $W/${R}_1.fastq.gz); o1=$(zcat $H/${R}_1.fastq.gz | md5sum | cut -c1-32); n2=$(m $W/${R}_2.fastq.gz); sleep 5
log "_1 regenerated $n1 ($(cat $W/${R}_1.fastq.gz.lines) lines), on moosefs $o1; _2 regenerated $n2 ($(cat $W/${R}_2.fastq.gz.lines) lines)"
[ "$n1" = "$o1" ] || { echo "ERROR regenerated _1 differs from the intact _1: format or content differs, _2 not replaced"; exit 1; }
[ "$(cat $W/${R}_1.fastq.gz.lines)" = "$(cat $W/${R}_2.fastq.gz.lines)" ] || { echo "ERROR _1 and _2 line counts differ"; exit 1; }
cp $W/${R}_2.fastq.gz $H/${R}_2.fastq.gz; c=$(zcat $H/${R}_2.fastq.gz | md5sum | cut -c1-32)
[ "$c" = "$n2" ] || { echo "ERROR copy of _2 on moosefs reads back $c, expected $n2"; exit 1; }
log "DONE: $H/${R}_2.fastq.gz replaced, $(stat -c %s $H/${R}_2.fastq.gz) bytes, read back whole, decompressed md5 $c"
