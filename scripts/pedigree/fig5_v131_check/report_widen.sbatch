#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J rwiden
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/rwiden.%x.%j.log
# Changes report again with g1_changes_report.py that widens each G1 interval to the full stretch of differing bases (audit 2026-12-04:
# PAN028 h2 chr10 335.g335 differed 33 bp past its piece). Same steps 1, 3, 4 as g1_final_check.sbatch, merqury and family check untouched.
# The old report is kept as report.TAG.{changes,summary,raised}.pre_widen.tsv; the new one must have the same changes and only widened intervals.
# usage: sbatch -J rwiden_SM report_widen.sbatch --version V --sample SM --rebuild DIR --fixes TSV --mq-final TAG
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
while [ $# -gt 0 ]; do case $1 in --version) V=$2;; --sample) SM=$2;; --rebuild) O=$2;; --fixes) FX=$2;; --mq-final) MQ=$2;; *) echo "ERROR unknown argument $1"; exit 2;; esac; shift 2; done
for v in V SM O FX MQ; do [ -n "${!v:-}" ] || { echo "ERROR missing $v"; exit 2; }; done
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; T=$D/scripts_tmp; cd $D; S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
log () { echo "[$(date -Is)] $*"; }
[ -e $O/report.$MQ.changes.pre_widen.tsv ] && { echo "ERROR $O/report.$MQ.changes.pre_widen.tsv exists"; exit 1; }
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/rwiden.$SM.XXXX); log "start $SM on $(hostname): rebuild $O, tag $MQ, work $W"
bash $T/g1_apply.sbatch --washu $D --sample $SM --version $V --runs g1/apply_$V/$SM/runs --tasks $O/tasks.tsv --anchor ex:5000 --vote more --out $W/applied2 --keep $O/merqury_filter.keep.txt --trim yes
for f in corrections.tsv trim.tsv; do cmp $W/applied2/$f $O/applied2/$f; done; log "round 2 apply equal to the rebuild"
python3 $T/g1_changes_report.py $S $D $V $SM $W/applied2 $O/final $FX $V $MQ $W/report
awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; print; next} $c["merqury_kmers_final"] > $c["merqury_kmers_orig"]' $W/report.changes.tsv > $W/report.raised.tsv
python3 - $O/report.$MQ.changes.tsv $W/report.changes.tsv <<'PY'
import csv, sys
a, b = [list(csv.DictReader(open(f), delimiter="\t")) for f in sys.argv[1:3]]
if [(r["contig"], r["change_id"]) for r in a] != [(r["contig"], r["change_id"]) for r in b]: sys.exit("ERROR the changes differ")
n = 0
for x, y in zip(a, b):
    d = {k for k in x if x[k] != y[k]}
    if not d: continue
    n += 1; print(f"widened {y['change_id']} {y['contig']}: release [{x['orig_start']}, {x['orig_end']}) -> [{y['orig_start']}, {y['orig_end']}), final [{x['final_start']}, {x['final_end']}) -> [{y['final_start']}, {y['final_end']}), fields {sorted(d)}")
    if int(y["orig_start"]) > int(x["orig_start"]) or int(y["orig_end"]) < int(x["orig_end"]): sys.exit("ERROR an interval shrank")
print(f"{len(b)} changes, {n} widened")
PY
for f in changes summary raised; do mv $O/report.$MQ.$f.tsv $O/report.$MQ.$f.pre_widen.tsv; cp $W/report.$f.tsv $O/report.$MQ.$f.tsv; done
log "raised after widening: $(($(wc -l < $O/report.$MQ.raised.tsv) - 1))"; rm -r $W; log "DONE $SM"
