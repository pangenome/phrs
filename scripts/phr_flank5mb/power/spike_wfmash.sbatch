#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 1-00:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07
# R1-M8 detection power: all-vs-one wfmash of one spiked flank (task i = line i of TARGETS) as in the final set
# (flank5mb_wfmash_split.sbatch: wfmash v0.23.0-41 -p 95 EXTRA --target-prefix <flank>), in two passes because the spiked flanks
# live in their own FASTA: (1) target from MOD, queries = QORIG names from the original FASTA, in K lists, P at a time;
# (2) target from MOD, queries = QMOD names from MOD (the spiked flanks, the target included, as the original -A lists include
# every flank). Each query is mapped on its own against the same one-target index, so the union equals one run over a FASTA
# holding all of them; checked with --mode none (MOD = unchanged flanks) against the final PAFs (spike_regression.sh).
# Writes DIR/<flank, :@#- as _>.paf.gz (pass 1 parts in order, then pass 2).
# usage: sbatch --array=1-N spike_wfmash.sbatch --orig FA_GZ --mod MOD_FA_GZ --qorig TXT --qmod TXT --targets TXT --out-dir DIR
#        --parts K --parallel P --extra ARGS
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
while [ $# -gt 0 ]; do case $1 in --orig) FA=$2;; --mod) MF=$2;; --qorig) QO=$2;; --qmod) QM=$2;; --targets) TG=$2;; --out-dir) O=$2;; --parts) K=$2;; --parallel) P=$2;; --extra) X=$2;; *) echo "ERROR unknown argument $1"; exit 2;; esac; shift 2; done
for v in FA MF QO QM TG O K P X SLURM_ARRAY_TASK_ID; do [ -n "${!v:-}" ] || { echo "ERROR missing $v"; exit 2; }; done
log () { echo "[$(date -Is)] $*"; }
WF=/moosefs/guarracino/pggb_wfmash023/wfmash/build/bin/wfmash; BGZ=$(ls -d /gnu/store/*htslib-1.19*/bin/bgzip | head -1)
SEQ=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $TG); [ -n "$SEQ" ] || { echo "ERROR no line $SLURM_ARRAY_TASK_ID in $TG"; exit 1; }
grep -qx -- "$SEQ" <(cut -f1 $MF.fai) || { echo "ERROR $SEQ not in $MF.fai"; exit 1; }
OUT=$O/$(echo "$SEQ" | tr ':@#-' '____').paf.gz; mkdir -p $O
[ -s $OUT ] && { log "exists $OUT, skip"; exit 0; }
N=${SLURM_CPUS_PER_TASK:-16}; T=$((N / P)); [ $((T * P)) -eq $N ] || { echo "ERROR $N cores not divisible by P $P"; exit 2; }
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/spikewf.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc at line ${LINENO}"' EXIT
awk -v k=$K -v w=$W '{print > (w "/q" (NR - 1) % k ".txt")}' $QO
log "target $SEQ from $MF; pass 1: $(wc -l < $QO) original queries of $FA in $K lists, $P at a time with $T threads; pass 2: $(wc -l < $QM) spiked queries; extra '$X'; host $(hostname); $($WF --version 2>&1 | head -1)"
export WF FA MF SEQ W T X
seq 0 $((K - 1)) | xargs -P $P -I{} bash -c 'set -euo pipefail; $WF -p 95 $X --target-prefix "$SEQ" -A $W/q{}.txt -t $T $MF $FA --quiet > $W/q{}.paf'
$WF -p 95 $X --target-prefix "$SEQ" -A $QM -t $N $MF --quiet > $W/mod.paf
for i in $(seq 0 $((K - 1))); do log "pass 1 part $i: $(wc -l < $W/q$i.paf) records"; done; log "pass 2: $(wc -l < $W/mod.paf) records"
cut -f6 $W/q*.paf $W/mod.paf | sort -u | grep -vqx -- "$SEQ" && { echo "ERROR records with a target other than $SEQ"; exit 1; }
cat $(for i in $(seq 0 $((K - 1))); do echo $W/q$i.paf; done) $W/mod.paf | $BGZ -l 9 -@ 4 > $W/out.paf.gz
cp $W/out.paf.gz $OUT.part; [ $(stat -c %s $W/out.paf.gz) -eq $(stat -c %s $OUT.part) ] || { echo "ERROR copy size differs"; exit 1; }
mv $OUT.part $OUT; log "done: $(cat $W/q*.paf $W/mod.paf | wc -l) records in $OUT"
