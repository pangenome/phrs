#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# Test of the reduced exact scheme for calling a subset of targets T: their own PAFs (all KEEP queries) plus, from every other
# KEEP target's PAF, only the records whose query is in T. The caller's impg queries are direct (records with the window's
# sequence as target or query), so for T this should equal the call from every PAF. Built from the final 500 kb PAFs
# (pafset_allF001), then called with flank5mb_phr_call.sbatch; compare with w500final33 (calls and per-window rows).
# usage: sbatch reverse_scheme_test.sbatch TARGETS_TXT OUT_DIR
set -euxo pipefail
TG=$1; O=$2; P=/moosefs/guarracino/HPRCv2/PHR_III; F=$P/flank5mb/xpF/pafset_allF001; K=$P/pggb_final33/keep18794.txt
PF=hprcv2.1Mb.telo_500kb_trimmed.all-vs-; BGZ=$(ls -d /gnu/store/*htslib-1.19*/bin/bgzip | head -1)
mkdir -p $O/paf; W=$(mktemp -d /scratch/guarracino/tmp/phrs/revtest.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc at line ${LINENO}"' EXIT
log () { echo "[$(date -Is)] $*"; }
awk -v f=$F -v p=$PF '{n = $1; gsub(/[:@#-]/, "_", n); print f "/" p n ".paf.gz"}' $K > $W/all.txt
awk -v f=$F -v p=$PF '{n = $1; gsub(/[:@#-]/, "_", n); print f "/" p n ".paf.gz"}' $TG > $W/own.txt
grep -vxFf $W/own.txt $W/all.txt > $W/other.txt
log "targets $(wc -l < $TG); own PAFs $(wc -l < $W/own.txt); other PAFs $(wc -l < $W/other.txt)"
while read f; do zcat $f | awk -F'\t' 'NR == FNR {k[$1]; next} $1 in k' $K - | $BGZ > $O/paf/$(basename $f); done < $W/own.txt
export TG W
xargs -P 16 -I{} bash -c 'set -eo pipefail; zcat {} | awk -F"\t" "NR == FNR {k[\$1]; next} \$1 in k" $TG - > $W/$(basename {} .paf.gz).rev' < $W/other.txt
find $W -name '*.rev' -print0 | xargs -0 cat | $BGZ > $O/paf/reverse.paf.gz
log "reverse records $(zcat $O/paf/reverse.paf.gz | wc -l) from $(find $W -name '*.rev' | wc -l) PAFs; own records $(for f in $O/paf/$PF*.paf.gz; do zcat $f; done | wc -l)"
bash $P/flank5mb/sat5mb/flank5mb_phr_call.sbatch --paf-dir $O/paf --sequences $TG --fai $P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz.fai --max 500000 \
  --impg /gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg --caller $P/flank5mb/check/mask/find-multichr-regions-incremental.py --out $O/call
log done
