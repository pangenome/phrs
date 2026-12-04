#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J famcheck
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/famcheck.%x.%j.log
# Family check of every difference of every change (user 2026-12-03: always, information only, never changes sequence).
# usage: sbatch family_check.sbatch --version V --sample SM --rebuild DIR --mq-final TAG [--out PREFIX]   (also run by g1_final_check.sbatch step 5)
# in: DIR/report.TAG.changes.tsv, DIR/final, merqury/V and merqury/TAG of SM; out: PREFIX.{sites,summary}.tsv, default PREFIX = DIR/report.TAG.family (family_sites.py)
set -euxo pipefail
while [ $# -gt 0 ]; do case $1 in --version) V=$2;; --sample) SM=$2;; --rebuild) O=$2;; --mq-final) MQ=$2;; --out) OP=$2;; *) echo "ERROR unknown argument $1"; exit 2;; esac; shift 2; done
for v in V SM O MQ; do [ -n "${!v:-}" ] || { echo "ERROR missing $v"; exit 2; }; done
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; T=$D/scripts_tmp; cd $D; OP=${OP:-$O/report.$MQ.family}; mkdir -p $(dirname $OP)
log () { echo "[$(date -Is)] $*"; }
[ -s $O/report.$MQ.changes.tsv ] || { echo "ERROR missing $O/report.$MQ.changes.tsv"; exit 1; }
[ -e $OP.sites.tsv ] && { echo "ERROR $OP.sites.tsv exists"; exit 1; }
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -u -d /scratch/$USER/tmp/phrs/famsites.$SM.XXXX)
trap 'rc=$?; rm -rf $W; echo "exit status $rc at line ${LINENO}"' EXIT
log "family check $SM $V on $(hostname): $O, merqury $MQ, work $W"
python3 $T/family_sites.py $D $V $SM $O/report.$MQ.changes.tsv $O/final $MQ $W $OP
log "calls per difference: $(tail -n +2 $OP.sites.tsv | cut -f13 | sort | uniq -c | tr '\n' ' ')"; log "DONE"
