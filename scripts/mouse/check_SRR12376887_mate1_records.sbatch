#!/bin/bash
#SBATCH -J sra887c -c 8 --mem=32G -t 1-00:00:00 -w octopus09
#SBATCH -o /moosefs/guarracino/HPRCv2/data/mouse_T2T/check_SRR12376887_mate1.%j.log
# Diagnosis job 2994584 found that mate 1 regenerated from SRA and the moosefs SRR12376887_1.fastq.gz have the same line count but
# differ from record 84,966,981 on (596 of 680 blocks of 1,000,000 records). This job tells whether the moosefs file holds the same
# reads in another order, or other content. For each side it writes one line per record: read number from the header, md5 of
# sequence + quality, and flags a malformed record (header not @, separator not +, sequence and quality of different length).
# It then sorts both by read number and counts read numbers on one side only, read numbers present twice, and same number with
# different content. Runs on octopus09, where the SRA file of job 2994584 is kept in /scratch.
set -euxo pipefail
H=/moosefs/guarracino/HPRCv2/data/mouse_T2T/hic; R=SRR12376887; SRA=/gnu/store/sjzg68akxlirqmm9vmmhrfvxnvdx7fa7-sra-tools-2.10.6/bin
W=/scratch/$USER/tmp/phrs/sra887diag; cd $W; log(){ echo "[$(date -Is)] $*"; }
log "host $(hostname), work $W, SRA $(stat -c %s $W/$R/$R.sra) bytes, old $(stat -c %s $H/${R}_1.fastq.gz) bytes"
rec(){ python3 -c '
import sys, hashlib
bad = 0; n = 0; it = iter(sys.stdin.buffer)
for h in it:
    s = next(it); p = next(it); q = next(it); n += 1
    ok = h[:1] == b"@" and p[:1] == b"+" and len(s) == len(q)
    if not ok:
        bad += 1
        if bad <= 20: print("MALFORMED record", n, h[:80], file=sys.stderr)
    sys.stdout.write("%s\t%s\n" % (h.split()[0].rsplit(b".", 1)[-1].decode(), hashlib.md5(s + q).hexdigest()))
print("records", n, "malformed", bad, file=sys.stderr)'; }
( $SRA/fastq-dump --split-spot -Z $W/$R/$R.sra 2> $W/dump2.log | awk '{r = int((NR - 1) / 4); if (r % 2 == 0) print}' | rec > $W/new.rec 2> $W/new.rec.log; echo "new pipe ${PIPESTATUS[*]}" >> $W/new.rec.log ) &
( zcat $H/${R}_1.fastq.gz | rec > $W/old.rec 2> $W/old.rec.log; echo "old pipe ${PIPESTATUS[*]}" >> $W/old.rec.log ) &
wait; cat $W/new.rec.log $W/old.rec.log; grep -q "new pipe 0 0 0" $W/new.rec.log; grep -q "old pipe 0 0" $W/old.rec.log
log "records written; read numbers out of order: new $(awk 'NR>1 && $1+0 != p+1 {c++} {p=$1} END {print c+0}' $W/new.rec), old $(awk 'NR>1 && $1+0 != p+1 {c++} {p=$1} END {print c+0}' $W/old.rec)"
awk 'NR>1 && $1+0 != p+1 && c++ < 20 {print "old order break at line", NR, "previous", p, "this", $1} {p=$1}' $W/old.rec
for s in new old; do LC_ALL=C sort -k1,1 -S 12G --parallel 4 -T $W $W/$s.rec > $W/$s.sorted; log "$s sorted, duplicated read numbers $(cut -f1 $W/$s.sorted | uniq -d | wc -l)"; done
LC_ALL=C join -t $'\t' -a1 -a2 -e NA -o 0,1.2,2.2 $W/new.sorted $W/old.sorted | awk -F'\t' '$2=="NA"{o++} $3=="NA"{n++} $2!="NA" && $3!="NA" && $2!=$3 {d++; if (d<=20) print "content differs read", $1 > "/dev/stderr"} $2==$3 {s++} END {printf "same %d, only in SRA %d, only in moosefs %d, same number different content %d\n", s, n, o, d}'
log DONE
