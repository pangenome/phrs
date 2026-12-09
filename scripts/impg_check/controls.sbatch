#!/bin/bash
#SBATCH -p workers,highmem,1tbmem -c 8 --mem 32G -t 4:00:00 --exclude octopus05,octopus06,octopus07
# Controls for the checked impg build (README.md step 2).
# Negative: the HG02391 chr14_parm -F 0.01 PAF (filtered to KEEP queries as reduced_call.sbatch does) indexed alone,
#   failing window queried with IMPG_CIGAR_CHECK_ALL=1: expect only OK lines and the same output as f773342.
# Positive: the same PAF plus the HG00097#1 chr21_parm PAF indexed as [HG02391, HG00097], queried with the list
#   reversed (the e2621af defect, which f773342 does not detect): expect FAIL lines.
# Usage: sbatch -o OUT/controls.%j.log controls.sbatch OUT CHECKED_IMPG
set -euxo pipefail
O=${1:?out dir}; CK=${2:?checked impg}
D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb
IMPG=/gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg
BGZ=$(ls -d /gnu/store/*htslib-1.19*/bin/bgzip | head -1)
SEQ='HG02391#2#JBHDXK010000043.1:16519-5016518_chr14_parm'; R="$SEQ:1490000-1495000"
A=$D/sat5mb/paf_F001/HG02391_2_JBHDXK010000043.1_16519_5016518_chr14_parm.paf.gz
B=$D/sat5mb/paf_F001/HG00097_1_CM094072.1_4314_5004313_chr21_parm.paf.gz
W=$(mktemp -d /scratch/guarracino/tmp/phrs/ctrl.XXXX); echo "work $W on $(hostname)"
log () { echo "[$(date -Is)] $*"; }
for f in $A $B; do zcat $f | awk -F'\t' 'NR == FNR {k[$1]; next} $1 in k' $D/keep18799.5Mb.txt - | $BGZ > $W/$(basename $f); done
log "records A $(zcat $W/$(basename $A) | wc -l), B $(zcat $W/$(basename $B) | wc -l)"
cnt () { awk -v p=$1 '$1 == p {n++} END {print n + 0}' $2; }
q () { $1 query --alignment-list $2 -i $3 -r "$4" --min-identity 0.95 --min-output-length 3000 --threads 1 -v 0; }
# negative control
echo $W/$(basename $A) > $W/neg.list; $IMPG index --alignment-list $W/neg.list -i $W/neg.impg -t 8
q $IMPG $W/neg.list $W/neg.impg "$R" > $W/neg.orig.out
export IMPG_CIGAR_CHECK_LOG=$W/neg.check.tsv IMPG_CIGAR_CHECK_ALL=1; q $CK $W/neg.list $W/neg.impg "$R" > $W/neg.check.out; unset IMPG_CIGAR_CHECK_ALL
log "negative: f773342 lines $(wc -l < $W/neg.orig.out), checked lines $(wc -l < $W/neg.check.out), outputs identical $(cmp -s $W/neg.orig.out $W/neg.check.out && echo yes || echo no); checks OK $(cnt OK $W/neg.check.tsv), FAIL $(cnt FAIL $W/neg.check.tsv)"
# positive control: index [A, B], query with [B, A]
printf '%s\n%s\n' $W/$(basename $A) $W/$(basename $B) > $W/ab.list; tac $W/ab.list > $W/ba.list
$IMPG index --alignment-list $W/ab.list -i $W/ab.impg -t 8
touch $W/pos.check.tsv $W/ab.check.tsv; export IMPG_CIGAR_CHECK_LOG=$W/pos.check.tsv; rc=0; q $CK $W/ba.list $W/ab.impg "$R" > $W/pos.check.out 2> $W/pos.err || rc=$?
log "positive: exit $rc, FAIL lines $(cnt FAIL $W/pos.check.tsv)"; head -c 600 $W/pos.err; head -3 $W/pos.check.tsv | cut -c1-300
# correct order on the two-file index: expect 0 FAIL
export IMPG_CIGAR_CHECK_LOG=$W/ab.check.tsv; q $CK $W/ab.list $W/ab.impg "$R" > $W/ab.check.out
log "two files, same order: lines $(wc -l < $W/ab.check.out), FAIL lines $(cnt FAIL $W/ab.check.tsv)"
cp $W/*.check.tsv $W/*.out $O/
log done
