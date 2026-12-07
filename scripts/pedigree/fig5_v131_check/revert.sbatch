#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 4:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J revert
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/revert.%x.%j.log
# Put back to the released allele the single differences that the family has only as released and that raise the person's
# merqury error k-mers (user 2026-12-03), on top of a rebuild's final. Run g1_final_check.sbatch on --out afterwards.
# usage: sbatch revert.sbatch --version V --sample SM --from DIR --family PREFIX --family-final DIR --exclude LIST|none --out NEW_DIR
#   DIR: rebuild whose final gets the reverts (tasks.tsv, merqury_filter.keep.txt, applied2/, final/); PREFIX.sites.tsv: family_sites.py
#   output computed on --family-final; LIST: change_id[:rel_start],... (handled elsewhere); the changes in DIR/dropped.txt are excluded too
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
while [ $# -gt 0 ]; do case $1 in --version) V=$2;; --sample) SM=$2;; --from) P=$2;; --family) FP=$2;; --family-final) FF=$2;; --exclude) EX=$2;; --out) OUT=$2;; *) echo "ERROR unknown argument $1"; exit 2;; esac; shift 2; done
for v in V SM P FP FF EX OUT; do [ -n "${!v:-}" ] || { echo "ERROR missing $v"; exit 2; }; done
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; T=$D/scripts_tmp; cd $D
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; BGZ=$(ls -d /gnu/store/*htslib-1.19*/bin/bgzip | head -1)
log () { echo "[$(date -Is)] $*"; }
[ -e $OUT ] && { echo "ERROR $OUT exists"; exit 1; }
for f in tasks.tsv merqury_filter.keep.txt applied2/corrections.tsv applied2/trim.tsv final/$SM#1.fa.gz final/$SM#2.fa.gz; do [ -s $P/$f ] || { echo "ERROR missing $P/$f"; exit 1; }; done
[ -s $FP.sites.tsv ] || { echo "ERROR missing $FP.sites.tsv"; exit 1; }
if [ -s $P/dropped.txt ]; then X=$(paste -sd, $P/dropped.txt); [ $EX = none ] && EX=$X || EX=$EX,$X; fi
log "start $SM $V on $(hostname): from $P, family $FP (on $FF), exclude $EX, out $OUT"
mkdir -p $OUT/applied2; cp $P/tasks.tsv $P/merqury_filter.keep.txt $OUT/; cp $P/applied2/corrections.tsv $P/applied2/trim.tsv $OUT/applied2/
if [ -e $P/dropped.txt ]; then cp $P/dropped.txt $OUT/; else : > $OUT/dropped.txt; fi
python3 $T/revert_list.py $S $D $V $SM $FP.sites.tsv $FF $EX $OUT/reverts.new.tsv
python3 $T/revert_apply.py $S $BGZ $P/final $OUT/final $OUT/reverts.new.tsv
# reverts.tsv = all reverts on top of the release: those of DIR (an earlier revert round) and the new ones
if [ -s $P/reverts.tsv ]; then cmp <(head -1 $P/reverts.tsv) <(head -1 $OUT/reverts.new.tsv); { cat $P/reverts.tsv; tail -n +2 $OUT/reverts.new.tsv; } > $OUT/reverts.tsv
else cp $OUT/reverts.new.tsv $OUT/reverts.tsv; fi
for h in 1 2; do log "hap $h length $(cut -f2 $P/final/$SM#$h.fa.gz.fai | paste -sd+ | bc) -> $(cut -f2 $OUT/final/$SM#$h.fa.gz.fai | paste -sd+ | bc)"; done
log "DONE $SM: $(($(wc -l < $OUT/reverts.new.tsv) - 1)) new reverts, $(($(wc -l < $OUT/reverts.tsv) - 1)) in all"
