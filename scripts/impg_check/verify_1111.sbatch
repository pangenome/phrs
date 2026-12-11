#!/bin/bash
#SBATCH -c 48 --mem 400G -t 1-00:00:00
# Verify the combined impg f773342 index of the 1,111 PAFs of job 2973090 (the run that panicked with "Invalid CIGAR operation: H").
# Reuses the PAFs that repro_full.sbatch rebuilt on its node (WDIR/paf, list WDIR/full.list), rebuilds the combined index as
# flank5mb_phr_call.sbatch did (-t 48) and runs impg_index_verify on every entry.
# Usage: sbatch -w NODE -o OUT/verify_1111.%j.log verify_1111.sbatch OUT VERIFY_BIN WDIR
set -euxo pipefail
O=${1:?out dir}; V=${2:?verifier}; WD=${3:?repro work dir}
IMPG=/gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg
log () { echo "[$(date -Is)] $*"; }
log "host $(hostname), $WD: $(wc -l < $WD/full.list) PAFs, $(du -sh $WD/paf | cut -f1)"
t0=$(date +%s); $IMPG index --alignment-list $WD/full.list -i $WD/verify.impg -t 48; log "impg index $(du -sh $WD/verify.impg | cut -f1), $(( $(date +%s) - t0 )) s"
$V $WD/verify.impg $WD/full.list $O/v1111 48
log done
