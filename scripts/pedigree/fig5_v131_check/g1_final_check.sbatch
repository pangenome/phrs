#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 24
#SBATCH --mem=96G
#SBATCH -t 1-00:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J fcheck
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/fcheck.%x.%j.log
# Merqury check of every change after the final polish (user 2026-12-03: a change must not raise the error k-mers, also after polish).
# usage: sbatch g1_final_check.sbatch --version V --sample SM --rebuild DIR --fixes TSV --mq-final TAG
#   DIR = g1_rebuild_person.sbatch output (tasks.tsv, merqury_filter.keep.txt, applied2/{corrections,trim}.tsv, final/)
# 1 G1 round 2 apply again (same keep list, --trim yes) on node scratch, to get the pre-polish FASTA the report needs;
#   its corrections.tsv and trim.tsv must equal DIR/applied2 (else exit)
# 2 merqury on DIR/final as merqury/TAG/SM, unless it exists
# 3 g1_changes_report.py (error k-mers within +- 1 kb of each change, release tag V vs TAG) -> DIR/report.TAG.{changes,summary}.tsv
# 4 DIR/report.TAG.raised.tsv: changes with more error k-mers after than before (header only when none)
# 5 family check of every difference of every change (user 2026-12-03: always, information only) -> DIR/report.TAG.family.{sites,summary}.tsv
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
while [ $# -gt 0 ]; do case $1 in --version) V=$2;; --sample) SM=$2;; --rebuild) O=$2;; --fixes) FX=$2;; --mq-final) MQ=$2;; *) echo "ERROR unknown argument $1"; exit 2;; esac; shift 2; done
for v in V SM O FX MQ; do [ -n "${!v:-}" ] || { echo "ERROR missing $v"; exit 2; }; done
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; T=$D/scripts_tmp; cd $D
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
log () { echo "[$(date -Is)] $*"; }
for f in tasks.tsv merqury_filter.keep.txt applied2/corrections.tsv applied2/trim.tsv final/$SM#1.fa.gz final/$SM#2.fa.gz; do [ -s $O/$f ] || { echo "ERROR missing $O/$f"; exit 1; }; done
[ -e $O/report.$MQ.changes.tsv ] && { echo "ERROR $O/report.$MQ.changes.tsv exists"; exit 1; }
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/fcheck.$SM.XXXX)
log "start $SM $V on $(hostname): rebuild $O, fixes $FX, merqury tag $MQ, work $W"
log "step 1 apply round 2 again"
bash $T/g1_apply.sbatch --washu $D --sample $SM --version $V --runs g1/apply_$V/$SM/runs --tasks $O/tasks.tsv --anchor ex:5000 --vote more --out $W/applied2 --keep $O/merqury_filter.keep.txt --trim yes
for f in corrections.tsv trim.tsv; do cmp $W/applied2/$f $O/applied2/$f || { echo "ERROR $f differs from $O/applied2/$f"; exit 1; }; done
log "step 1 ok: corrections.tsv and trim.tsv equal to the rebuild ($(grep -c '^applied' $O/applied2/corrections.tsv) applied pieces)"
if [ -s merqury/$MQ/$SM/$SM.qv ]; then log "step 2 merqury/$MQ/$SM exists: $(tr '\n' ' ' < merqury/$MQ/$SM/$SM.qv)"
else log "step 2 merqury on $O/final"; bash $T/merqury_run.sbatch $D $SM $O/final $MQ; fi
log "step 3 changes report"
python3 $T/g1_changes_report.py $S $D $V $SM $W/applied2 $O/final $FX $V $MQ $O/report.$MQ
log "step 4 changes with more error k-mers after than before"
awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; print; next} $c["merqury_kmers_final"] > $c["merqury_kmers_orig"]' $O/report.$MQ.changes.tsv > $O/report.$MQ.raised.tsv
log "changes $(($(wc -l < $O/report.$MQ.changes.tsv) - 1)), raised $(($(wc -l < $O/report.$MQ.raised.tsv) - 1))"; cat $O/report.$MQ.raised.tsv
log "step 5 family check of every difference (information only)"; bash $T/family_check.sbatch --version $V --sample $SM --rebuild $O --mq-final $MQ
rm -r $W; log "DONE $SM"
