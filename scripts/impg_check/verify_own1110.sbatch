#!/bin/bash
#SBATCH -c 48 --mem 300G -t 1-00:00:00 --exclude octopus05,octopus06,octopus07
# Rebuild the 1,110 own PAFs of job 2973090 (as repro_full.sbatch: queries in sat5mb.queries.txt, bgzip 1.19), the set
# that still panics without reverse.paf.gz (repro 2974651 "own_only"), build the impg f773342 combined index (-t 48),
# verify every entry with impg_index_verify, and rerun the failing query on the same index.
# Usage: sbatch -o OUT/verify_own1110.%j.log [--export=ALL,OD=DIR,TAG=NAME] verify_own1110.sbatch OUT VERIFY_BIN
# OD: directory of the own PAFs (default sat5mb/paf_F001), TAG: output prefix (default vown1110).
set -euxo pipefail
O=${1:?out dir}; V=${2:?verifier}
S=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/sat5mb; OD=${OD:-$S/paf_F001}; TAG=${TAG:-vown1110}; K=$S/sat5mb.queries.txt; TG=$S/sat5mb.targets.txt
IMPG=/gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg
BGZ=$(ls -d /gnu/store/*htslib-1.19*/bin/bgzip | head -1)
R='HG02391#2#JBHDXK010000043.1:16519-5016518_chr14_parm:1490000-1495000'
log () { echo "[$(date -Is)] $*"; }
W=$(mktemp -d /scratch/guarracino/tmp/phrs/vown.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT; mkdir $W/paf; log "work $W on $(hostname), $(df -h $W | tail -1), own PAFs from $OD, tag $TAG"
awk -v d=$OD '{n = $1; gsub(/[:@#-]/, "_", n); print d "/" n ".paf.gz"}' $TG > $W/own.txt
export K W BGZ
xargs -P 24 -I{} bash -c 'set -eo pipefail; zcat {} | awk -F"\t" "NR == FNR {k[\$1]; next} \$1 in k" $K - | $BGZ > $W/paf/$(basename {})' < $W/own.txt
find $W/paf -name "*.paf.gz" | sort > $W/own.list; log "own PAFs $(wc -l < $W/own.list), $(du -sh $W/paf | cut -f1)"
t0=$(date +%s); $IMPG index --alignment-list $W/own.list -i $W/idx.impg -t 48; log "impg index $(du -sh $W/idx.impg | cut -f1), $(( $(date +%s) - t0 )) s (2974651 own_only: 14G)"
rc=0; RUST_BACKTRACE=1 $IMPG query --alignment-list $W/own.list -i $W/idx.impg -r "$R" --min-identity 0.95 --min-output-length 3000 --threads 1 -v 0 > $W/q.out 2> $W/q.err || rc=$?
log "query exit $rc, lines $(wc -l < $W/q.out), $(grep -m1 -o 'panicked at .*\|Invalid CIGAR.*' $W/q.err | tr '\n' ' ')"
$V $W/idx.impg $W/own.list $O/$TAG 48
cp $W/own.list $O/$TAG.list
log done
