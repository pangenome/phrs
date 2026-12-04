#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 24
#SBATCH --mem=128G
#SBATCH -t 2-00:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/round3.%x.%j.log
# G1 round 3 (user 2026-12-03): drop the pieces whose error k-mers rose after the final polish (g1_final_check report raised.tsv),
# then redo round 2 apply (--trim yes), polish and manual fixes exactly as g1_rebuild_person.sbatch steps 6-8.
# usage: sbatch g1_round3.sbatch --version V --sample SM --from DIR --drop LOCUS[,LOCUS...]|none --fixes TSV --out NEW_DIR
#   --drop none: same pieces, only the manual fixes table changes
#   DIR = previous rebuild dir (tasks.tsv, merqury_filter.keep.txt); every dropped locus must be in its keep list
# out NEW_DIR (new): tasks.tsv, merqury_filter.keep.txt (= DIR keep list minus the dropped loci), dropped.txt, applied2/*.tsv, final/
#   (layout read by g1_final_check.sbatch); work on node scratch
set -euxo pipefail
while [ $# -gt 0 ]; do case $1 in --version) V=$2;; --sample) SM=$2;; --from) P=$2;; --drop) DR=$2;; --fixes) FX=$2;; --out) O=$2;; *) echo "ERROR unknown argument $1"; exit 2;; esac; shift 2; done
for v in V SM P DR FX O; do [ -n "${!v:-}" ] || { echo "ERROR missing $v"; exit 2; }; done
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; T=$D/scripts_tmp; cd $D
log () { echo "[$(date -Is)] $*"; }
[ -e $O ] && { echo "ERROR $O exists; use a new dir"; exit 1; }
for f in tasks.tsv merqury_filter.keep.txt; do [ -s $P/$f ] || { echo "ERROR missing $P/$f"; exit 1; }; done
FXA=$(realpath $FX); OUT=$(realpath -m $O); mkdir -p $OUT /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/round3.$SM.XXXX)
trap 'rc=$?; rm -rf $W; echo "exit status $rc at line ${LINENO}"' EXIT; trap 'exit 143' TERM
log "round 3 $SM $V on $(hostname): from $P, drop $DR, fixes $FXA, out $OUT, work $W, cpus $SLURM_CPUS_PER_TASK"
cp $P/tasks.tsv $OUT/tasks.tsv; if [ $DR = none ]; then : > $OUT/dropped.txt; else echo "${DR//,/$'\n'}" > $OUT/dropped.txt; fi
while read -r l; do grep -qx "$l" $P/merqury_filter.keep.txt || { echo "ERROR $l not in $P/merqury_filter.keep.txt"; exit 1; }; done < $OUT/dropped.txt
if [ -s $OUT/dropped.txt ]; then grep -vxF -f $OUT/dropped.txt $P/merqury_filter.keep.txt > $OUT/merqury_filter.keep.txt; else cp $P/merqury_filter.keep.txt $OUT/merqury_filter.keep.txt; fi
log "keep list: $(wc -l < $OUT/merqury_filter.keep.txt) of $(wc -l < $P/merqury_filter.keep.txt) loci ($(wc -l < $OUT/dropped.txt) dropped: $(tr '\n' ' ' < $OUT/dropped.txt))"
log "step 6 G1 round 2 apply"
bash $T/g1_apply.sbatch --washu $D --sample $SM --version $V --runs g1/apply_$V/$SM/runs --tasks $OUT/tasks.tsv --anchor ex:5000 --vote more --out $W/applied2 --keep $OUT/merqury_filter.keep.txt --trim yes
mkdir -p $OUT/applied2; cp $W/applied2/*.tsv $OUT/applied2/
log "step 7 polish"; bash $T/g1_polish_all.sbatch --washu $D --sample $SM --version $V --in-dir $W/applied2 --out $W/polished2
log "step 8 manual fixes"; F=$(cd $D && bash $T/g1_manual_fixes.sh $D $V $SM $W/polished2/norm $W/fix $FXA | tail -1)
mkdir -p $OUT/final; for h in 1 2; do for x in fa.gz fa.gz.fai fa.gz.gzi; do cp $F/$SM#$h.$x $OUT/final/; done; cmp $F/$SM#$h.fa.gz $OUT/final/$SM#$h.fa.gz; done
log "final $F copied to $OUT/final (cmp ok)"; log "DONE $SM"
