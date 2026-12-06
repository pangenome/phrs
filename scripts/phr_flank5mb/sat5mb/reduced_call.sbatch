#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 48
#SBATCH --mem=200G
#SBATCH -t 4-00:00:00
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# Exact PHR call of a subset of targets T from all-vs-one PAFs, reading only what the caller uses (validated at 500 kb by
# reverse_scheme_test.sbatch: 20/20 calls and 709/709 windows equal to the call from every PAF): the PAFs of T (records with a
# query in KEEP) plus, from the PAF of every other KEEP target, the records whose query is in T. Then flank5mb_phr_call.sbatch.
# PAF of target X: OWN_DIR/PREFIX<X, :@#- as _>.paf.gz for X in T and REV_DIR/PREFIX<X ...>.paf.gz for the others (REV_DIR may hold
# PAFs made with T as the only queries). Reads the other PAFs P_READ at a time (moosefs).
# usage: sbatch reduced_call.sbatch --own-dir DIR --rev-dir DIR --prefix STR --keep KEEP --targets T --fai FAI --max BP --out PREFIX [--readers P_READ]
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
PFX=""; RD=8
while [ $# -gt 0 ]; do case $1 in --own-dir) OD=$2;; --rev-dir) VD=$2;; --prefix) PFX=$2;; --keep) K=$2;; --targets) TG=$2;; --fai) FAI=$2;; --max) MAX=$2;; --out) O=$2;; --readers) RD=$2;; *) echo "ERROR unknown argument $1"; exit 2;; esac; shift 2; done
for v in OD VD K TG FAI MAX O; do [ -n "${!v:-}" ] || { echo "ERROR missing $v"; exit 2; }; done
P=/moosefs/guarracino/HPRCv2/PHR_III; BGZ=$(ls -d /gnu/store/*htslib-1.19*/bin/bgzip | head -1)
log () { echo "[$(date -Is)] $*"; }
W=$(mktemp -d /scratch/guarracino/tmp/phrs/redcall.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc at line ${LINENO}"' EXIT; mkdir $W/paf
name () { awk -v d=$1 -v p="$PFX" '{n = $1; gsub(/[:@#-]/, "_", n); print d "/" p n ".paf.gz"}'; }
name $OD < $TG > $W/own.txt; grep -vxFf $TG $K | name $VD > $W/other.txt
while read f; do [ -s $f ] || { echo "ERROR missing $f"; exit 1; }; done < <(cat $W/own.txt $W/other.txt)
log "targets $(wc -l < $TG), own PAFs $(wc -l < $W/own.txt) from $OD, other PAFs $(wc -l < $W/other.txt) from $VD, readers $RD"
export K TG W BGZ
xargs -P $RD -I{} bash -c 'set -eo pipefail; zcat {} | awk -F"\t" "NR == FNR {k[\$1]; next} \$1 in k" $K - | $BGZ > $W/paf/$(basename {})' < $W/own.txt
log "own PAFs filtered to KEEP queries"
xargs -P $RD -I{} bash -c 'set -eo pipefail; zcat {} | awk -F"\t" "NR == FNR {k[\$1]; next} \$1 in k" $TG - > $W/$(basename {} .paf.gz).rev' < $W/other.txt
find $W -maxdepth 1 -name '*.rev' -print0 | xargs -0 cat | $BGZ > $W/paf/reverse.paf.gz
log "reverse records $(zcat $W/paf/reverse.paf.gz | wc -l) from $(find $W -maxdepth 1 -name '*.rev' | wc -l) PAFs; own records $(find $W/paf -name '*.paf.gz' ! -name reverse.paf.gz -print0 | xargs -0 zcat | wc -l)"
find $W -maxdepth 1 -name '*.rev' -delete
bash $P/flank5mb/sat5mb/flank5mb_phr_call.sbatch --paf-dir $W/paf --sequences $TG --fai $FAI --max $MAX \
  --impg /gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg --caller $P/flank5mb/check/mask/find-multichr-regions-incremental.py --out $O
log done
