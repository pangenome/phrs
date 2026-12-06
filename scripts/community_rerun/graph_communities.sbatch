#!/bin/bash
#SBATCH -p allnodes
#SBATCH -c 48
#SBATCH --mem=900G
#SBATCH -t 2-00:00:00
# Communities from the rebuilt pggb graph without the 28 problem flanks (pggb_similarity.sbatch output), with the
# paper's commands: detect_communities.R --similarity on the decompressed odgi similarity table (never piped into the
# reader), arm-level Leiden, arm-level UPGMA (upgma_arms.R), sequence-level Leiden at the paper's parameters (k-NN 75,
# resolution 0.8) and with the scan of rerun_communities.sbatch, then 1,000 arm-level Leiden seeds (arm_leiden_seeds.R)
# with the paper's arm partition as reference, and compare_partitions.py against the paper's assignments and against
# the communities computed from the paper's Jaccard matrix minus the 22 dropped PHR sequences (similarity_clean/out).
# usage: sbatch graph_communities.sbatch --sim SIM_TSV_GZ --n SEQUENCES --scripts DIR --out DIR (new; on node scratch)
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
while [ $# -gt 0 ]; do case $1 in --sim) SIM=$2;; --n) N=$2;; --scripts) SD=$2;; --out) O=$2;; *) echo "ERROR unknown argument $1"; exit 2;; esac; shift 2; done
for v in SIM N SD O; do [ -n "${!v:-}" ] || { echo "ERROR missing $v"; exit 2; }; done
[ -e $O ] && { echo "ERROR $O exists"; exit 1; }; mkdir -p $O
log () { echo "[$(date -Is)] $*"; }
P=/gnu/store/0hfxwjm2jip5i3ydmyy60w44cy466283-profile; export R_LIBS_SITE=$P/site-library; R=$P/bin/Rscript
PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3
DC=/moosefs/guarracino/HPRCv2/scripts/community/detect_communities.R
S=/moosefs/guarracino/HPRCv2/PHR_III/similarity; C=/moosefs/guarracino/HPRCv2/PHR_III/similarity_clean/out
log "host $(hostname); $($R --version 2>&1 | head -1); sim $SIM ($(stat -c %s $SIM) bytes); expected sequences $N; detect_communities.R md5 $(md5sum < $DC | cut -c1-32)"
T=$O/$(basename $SIM .gz)
pigz -dc -p 16 $SIM > $T
L=$(wc -l < $T); log "decompressed $T: $L lines ($(stat -c %s $T) bytes)"
[ $L -eq $(( N * N + 1 )) ] || { echo "ERROR expected N*N+1 = $(( N * N + 1 )) lines (all ordered pairs and the header), found $L"; exit 1; }
log "arm-level Leiden"
$R $DC --similarity $T --organism human --level arm --output-prefix $O/arm
log "arm-level UPGMA"
$R $SD/upgma_arms.R $O/arm.dist_matrix.tsv $O/arm-upgma.communities.tsv
log "sequence-level Leiden at the paper's parameters (k-NN 75, resolution 0.8)"
$R $DC --similarity $T --organism human --level sequence --k-nn 75 --resolution-min 0.8 --resolution-max 0.8 --resolution-step 0.1 --output-prefix $O/seq-k75-r0.8
log "sequence-level Leiden with the scan"
$R $DC --similarity $T --organism human --level sequence --k-nn 50 --k-nn-scan 10,25,50,75,100,125 \
  --resolution-min 0.1 --resolution-max 3.0 --resolution-step 0.1 --output-prefix $O/seq
rm $T; log "removed $T"
log "arm-level Leiden, 1,000 seeds"
awk -F'\t' 'NR == FNR {if (FNR > 1) m[$1]; next} FNR == 1 || ($1 in m)' $O/arm.dist_matrix.tsv $S/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv > $O/arm-leiden.reference.tsv
log "paper arms without PHRs in this graph (left out of the seed reference): $(awk -F'\t' 'NR == FNR {if (FNR > 1) m[$1]; next} FNR > 1 && !($1 in m) {printf "%s ", $1}' $O/arm.dist_matrix.tsv $S/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv)"
$R $SD/arm_leiden_seeds.R $O/arm.dist_matrix.tsv $O/arm-leiden.reference.tsv 1000 $O/arm-leiden
log "comparisons"
cmp () { log "compare $1 vs $2"; $PY $SD/compare_partitions.py $1 $2 "$3"; }
cmp $O/arm.arm-leiden.communities.tsv $S/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv "arm Leiden: new graph vs paper"
cmp $O/arm-upgma.communities.tsv $S/hprcv2.1Mb.subtelo.arm-upgma-k14.assignments.tsv "arm UPGMA: new graph vs paper"
cmp $O/seq-k75-r0.8.seq-leiden.communities.tsv $S/hprcv2.1Mb.subtelo.seq-leiden-k50.assignments.tsv "sequence Leiden k75 r0.8: new graph vs paper"
cmp $O/arm.arm-leiden.communities.tsv $C/clean/arm.arm-leiden.communities.tsv "arm Leiden: new graph vs paper matrix minus 22"
cmp $O/arm-upgma.communities.tsv $C/clean/arm-upgma.communities.tsv "arm UPGMA: new graph vs paper matrix minus 22"
cmp $O/seq-k75-r0.8.seq-leiden.communities.tsv $C/fixed/clean.seq-k75-r0.8.seq-leiden.communities.tsv "sequence Leiden k75 r0.8: new graph vs paper matrix minus 22"
cmp $O/seq.seq-leiden.communities.tsv $C/clean/seq.seq-leiden.communities.tsv "sequence Leiden scan: new graph vs paper matrix minus 22"
ls -la $O
log "done: $O"
