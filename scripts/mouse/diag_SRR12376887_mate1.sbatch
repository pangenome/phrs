#!/bin/bash
#SBATCH -J sra887d -c 4 --mem=16G -t 1-00:00:00 --exclude=octopus05,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/data/mouse_T2T/diag_SRR12376887_mate1.%j.log
# Job 2994560 regenerated mate 1 of SRR12376887 with the same line count (2,718,943,348) as the intact _1 on moosefs but a different md5,
# and the first 200,000 records are identical. This job locates the difference: md5 of every block of 4,000,000 lines (1,000,000 records)
# of the regenerated mate 1 and of the moosefs _1, then prints the first differing lines of each differing block (both sides, mouse
# public data). The SRA file and the per-block tables stay in the work dir, which is kept, for the replacement step.
set -euxo pipefail
H=/moosefs/guarracino/HPRCv2/data/mouse_T2T/hic; R=SRR12376887; SRA=/gnu/store/sjzg68akxlirqmm9vmmhrfvxnvdx7fa7-sra-tools-2.10.6/bin; log(){ echo "[$(date -Is)] $*"; }
mkdir -p /scratch/$USER/tmp/phrs; W=/scratch/$USER/tmp/phrs/sra887diag; mkdir -p $W; cd $W; log "host $(hostname), work $W (kept), scratch free $(df -h --output=avail /scratch | tail -1)"
[ -s $W/$R/$R.sra ] || $SRA/prefetch --max-size 200G -O $W $R; $SRA/vdb-validate $W/$R/$R.sra; log "SRA $(stat -c %s $W/$R/$R.sra) bytes, validated"
hashblocks(){ python3 -c '
import sys, hashlib
h = hashlib.md5(); n = 0; b = 0
for line in sys.stdin.buffer:
    h.update(line); n += 1
    if n % 4000000 == 0:
        print(b, h.hexdigest()); b += 1; h = hashlib.md5()
if n % 4000000: print(b, h.hexdigest())
print("lines", n, file=sys.stderr)'; }
set +e
$SRA/fastq-dump --split-spot -Z $W/$R/$R.sra 2> $W/dump.log | awk '{r = int((NR - 1) / 4); if (r % 2 == 0) print}' | hashblocks > $W/new.blocks 2> $W/new.n; s1=("${PIPESTATUS[@]}")
zcat $H/${R}_1.fastq.gz | hashblocks > $W/old.blocks 2> $W/old.n; s2=("${PIPESTATUS[@]}"); set -e
log "pipe status new ${s1[*]} old ${s2[*]}; new $(cat $W/new.n), old $(cat $W/old.n)"; [ "${s1[*]} ${s2[*]}" = "0 0 0 0 0" ] || { echo "ERROR pipe failed"; cat $W/dump.log; exit 1; }
paste $W/new.blocks $W/old.blocks | awk '$2 != $4 {print $1}' > $W/diff.blocks; log "differing blocks of 1,000,000 records: $(wc -l < $W/diff.blocks) of $(wc -l < $W/new.blocks): $(head -20 $W/diff.blocks | tr '\n' ' ')"
for b in $(head -3 $W/diff.blocks); do s=$((b * 4000000 + 1)); e=$(((b + 1) * 4000000))
  diff <($SRA/fastq-dump --split-spot -Z -N $((b * 1000000 + 1)) -X $(((b + 1) * 1000000)) $W/$R/$R.sra 2>/dev/null | awk '{r = int((NR - 1) / 4); if (r % 2 == 0) print}') <(zcat $H/${R}_1.fastq.gz | sed -n "${s},${e}p;${e}q") | head -12 | cut -c1-160; true
done
log DONE
