#!/bin/bash
#SBATCH -p workers,highmem,1tbmem -c 48 --mem 200G -t 1-00:00:00 --exclude octopus05,octopus06,octopus07
# README.md step 3: rebuild exactly the 1,111 PAFs of job 2973090 (reduced_call.sbatch filtering, same inputs) and query
# the failing window with impg f773342: (1) one combined index (-i, as flank5mb_phr_call.sbatch does; expect the panic),
# (2) one index per file (--index-mode per-file, same binary), then the combined index on two reduced sets:
# (3) HG02391 own PAF + reverse.paf.gz, (4) the 1,110 own PAFs without reverse.paf.gz.
# Usage: sbatch -o OUT/repro_full.%j.log repro_full.sbatch OUT
set -euxo pipefail
O=${1:?out dir}
P=/moosefs/guarracino/HPRCv2/PHR_III; S=$P/flank5mb/sat5mb
OD=$S/paf_F001; VD=$S/paf_rev_F001; K=$S/sat5mb.queries.txt; TG=$S/sat5mb.targets.txt; RD=8
IMPG=/gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg
BGZ=$(ls -d /gnu/store/*htslib-1.19*/bin/bgzip | head -1)
SEQ='HG02391#2#JBHDXK010000043.1:16519-5016518_chr14_parm'; R="$SEQ:1490000-1495000"
OWNA=HG02391_2_JBHDXK010000043.1_16519_5016518_chr14_parm.paf.gz
log () { echo "[$(date -Is)] $*"; }
W=$(mktemp -d /scratch/guarracino/tmp/phrs/hfull.XXXX); mkdir $W/paf; log "work $W on $(hostname), $(df -h $W | tail -1)"
name () { awk -v d=$1 '{n = $1; gsub(/[:@#-]/, "_", n); print d "/" n ".paf.gz"}'; }
name $OD < $TG > $W/own.txt; grep -vxFf $TG $K | name $VD > $W/other.txt
log "targets $(wc -l < $TG), own PAFs $(wc -l < $W/own.txt), other PAFs $(wc -l < $W/other.txt)"
export K TG W BGZ
xargs -P $RD -I{} bash -c 'set -eo pipefail; zcat {} | awk -F"\t" "NR == FNR {k[\$1]; next} \$1 in k" $K - | $BGZ > $W/paf/$(basename {})' < $W/own.txt
xargs -P $RD -I{} bash -c 'set -eo pipefail; zcat {} | awk -F"\t" "NR == FNR {k[\$1]; next} \$1 in k" $TG - > $W/$(basename {} .paf.gz).rev' < $W/other.txt
find $W -maxdepth 1 -name '*.rev' -print0 | xargs -0 cat | $BGZ > $W/paf/reverse.paf.gz
find $W -maxdepth 1 -name '*.rev' -delete
log "reverse records $(zcat $W/paf/reverse.paf.gz | wc -l) (2973090: 11556002), reverse.paf.gz $(stat -c %s $W/paf/reverse.paf.gz) bytes"
find $W/paf -name "*.paf.gz" | sort > $W/full.list; log "full list $(wc -l < $W/full.list) PAFs, $(du -sh $W/paf | cut -f1)"
q () { # name list [index args]; records exit, output lines and the panic message
  local n=$1 l=$2; shift 2; local rc=0
  RUST_BACKTRACE=1 $IMPG query --alignment-list $l "$@" -r "$R" --min-identity 0.95 --min-output-length 3000 --threads 1 -v 0 > $W/$n.out 2> $W/$n.err || rc=$?
  log "$n: query exit $rc, output lines $(wc -l < $W/$n.out), panic: $(grep -m1 -o "panicked at .*\|Invalid CIGAR.*" $W/$n.err | tr '\n' ' ')"
  head -c 1500 $W/$n.err; cp $W/$n.out $W/$n.err $O/
}
run () { # name list: combined index
  local n=$1 l=$2 t0=$(date +%s)
  $IMPG index --alignment-list $l -i $W/$n.impg -t 48
  log "$n: combined index $(du -sh $W/$n.impg | cut -f1), $(( $(date +%s) - t0 )) s"
  q $n $l -i $W/$n.impg; rm -f $W/$n.impg
}
run full $W/full.list
t0=$(date +%s); $IMPG index --alignment-list $W/full.list --index-mode per-file -t 48; log "per-file indexes built, $(( $(date +%s) - t0 )) s, $(find $W/paf -name '*.impg' | wc -l) files"
q perfile $W/full.list --index-mode per-file
printf '%s\n%s\n' $W/paf/$OWNA $W/paf/reverse.paf.gz > $W/ownA_rev.list; run ownA_rev $W/ownA_rev.list
grep -v '/reverse.paf.gz$' $W/full.list > $W/own_only.list; run own_only $W/own_only.list
cp $W/full.list $O/full.list
log done
