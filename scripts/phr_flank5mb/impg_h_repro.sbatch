#!/bin/bash
#SBATCH -c 8 --mem 32G -t 4:00:00 --exclude octopus05,octopus06,octopus07
# Reproduce the 2973090 panic "Invalid CIGAR operation: H" on one PAF: the -F 0.01 PAF of HG02391#2 chr14_parm,
# filtered to KEEP queries as reduced_call.sbatch does, indexed alone, queried on the failing window.
# If it panics, print the CIGAR bytes impg would read: for each record overlapping the window, the 20 bytes at its cg:Z offset.
# Usage: sbatch -o OUT/repro.%j.log impg_h_repro.sbatch OUT
set -euxo pipefail
O=${1:?out dir}
D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb
IMPG=/gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg
BGZ=$(ls -d /gnu/store/*htslib-1.19*/bin/bgzip | head -1)
SEQ='HG02391#2#JBHDXK010000043.1:16519-5016518_chr14_parm'
F=$D/sat5mb/paf_F001/HG02391_2_JBHDXK010000043.1_16519_5016518_chr14_parm.paf.gz
W=$(mktemp -d /scratch/guarracino/tmp/phrs/hrepro.XXXX); echo "work $W on $(hostname)"
echo "$(date) filter"
zcat $F | awk -F'\t' 'NR == FNR {k[$1]; next} $1 in k' $D/keep18799.5Mb.txt - | $BGZ > $W/own.paf.gz
echo "records kept $(zcat $W/own.paf.gz | wc -l) of $(zcat $F | wc -l)"
echo $W/own.paf.gz > $W/paf.list
echo "$(date) index"
$IMPG index --alignment-list $W/paf.list -i $W/idx.impg -t 8
echo "$(date) query"
rc=0; RUST_BACKTRACE=1 $IMPG query --alignment-list $W/paf.list -i $W/idx.impg -r "$SEQ:1490000-1495000" --min-identity 0.95 --min-output-length 3000 --threads 1 -v 0 > $W/q.out 2> $W/q.err || rc=$?
echo "query exit $rc, output lines $(wc -l < $W/q.out)"; head -c 3000 $W/q.err
echo "$(date) done"
