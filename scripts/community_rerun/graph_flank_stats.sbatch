#!/bin/bash
#SBATCH -p allnodes
#SBATCH -c 16
#SBATCH --mem=128G
#SBATCH -t 2-00:00:00
# The unique-sequence flank control (100 kb centromere-ward of each PHR, analyze_hic_communities.py --flanking-kb 100)
# and the 10 kb PHR statistics, as cited in the Results and Methods, on the graph without the 28 ends. First a regression
# test: paper inputs, HG002 Hi-C 50 kb flank, must equal analysis/human/flanking/50000bp/hg002_global_test.tsv.
# usage: sbatch graph_flank_stats.sbatch NEW_SIM_TSV_GZ NEW_ARM_DIST (paper arm order) NEW_CALLS SCRIPTS_DIR OUT_DIR (new)
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
SIM=$1; AD=$2; CALLS=$3; SD=$4; O=$5; [ -e $O ] && { echo "ERROR $O exists"; exit 1; }; mkdir -p $O
log () { echo "[$(date -Is)] $*"; }
HC=/moosefs/guarracino/HPRCv2/PHR_III/HiC; REF=/moosefs/guarracino/HPRCv2/PHR_III/analysis/human/flanking/50000bp/hg002_global_test.tsv
log "host $(hostname); sim $SIM; arm dist $AD; calls $CALLS"
EXTRA="--flanking-kb 100" bash $SD/contact_stats.sbatch --sample HG002 --matrix $HC/HG002/hicpro_output/cool/HG002.mcool --resolution 50000 --fai $HC/HG002/HG002.fa.gz.fai --out $O/regression_flank_HG002_hic_50000
cmp $O/regression_flank_HG002_hic_50000/hg002_global_test.tsv $REF && log "regression test passed: identical to $REF"
pids=""
for g in HG002 CHM13; do for r in 50000 20000 10000; do
  SIM_TSV=$SIM PHR_TSV=$CALLS ARM_DIST=$AD EXTRA="--flanking-kb 100" bash $SD/contact_stats.sbatch --sample $g --matrix $HC/$g/hicpro_output/cool/$g.mcool --resolution $r --fai $HC/$g/$g.fa.gz.fai --out $O/flank_${g}_hic_$r & pids="$pids $!"
done
  SIM_TSV=$SIM PHR_TSV=$CALLS ARM_DIST=$AD bash $SD/contact_stats.sbatch --sample $g --matrix $HC/$g/hicpro_output/cool/$g.mcool --resolution 10000 --fai $HC/$g/$g.fa.gz.fai --out $O/phr_${g}_hic_10000 & pids="$pids $!"
done
for p in $pids; do wait $p; done  # each wait returns that process's status, so set -e stops on a failure
for f in $O/*/*_global_test.tsv; do log "$f: $(tr '\n' ' ' < $f)"; done
log "done: $O"
