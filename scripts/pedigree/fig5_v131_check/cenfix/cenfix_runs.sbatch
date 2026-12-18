#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 2:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
# Drawn runs from class winners, exactly as the runs() step of p1_post.sbatch (plotter ROOT parents[4] -> parents[1], fig5_runs.sh),
# for scans that p1_post main does not cover here (released v1.3.1 paternal scan, permuted pairs).
# usage: cenfix_runs.sbatch SCRIPTS_DIR CID:FAI_DIR:SIMILARITY_DIR:OUT_DIR ...   (OUT_DIR new; SCRIPTS_DIR holds fig5_runs.sh, fig5_ribbon_plotter.py)
set -euxo pipefail
SC=$1; shift
log () { echo "[$(date -Is)] $*"; }
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/cfruns.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
log "host $(hostname) job $SLURM_JOB_ID scripts $SC python $(python3 --version 2>&1)"; md5sum $SC/fig5_runs.sh $SC/fig5_ribbon_plotter.py
sed 's/parents\[4\]/parents[1]/' $SC/fig5_ribbon_plotter.py > $W/fig5_ribbon_plotter.py
[ $(grep -c 'parents\[1\]' $W/fig5_ribbon_plotter.py) -eq 1 ] || { echo "ERROR plotter ROOT line not found once"; exit 1; }
export FIG5_PLOTTER=$W/fig5_ribbon_plotter.py
for s in "$@"; do IFS=: read CID FAI SIM OUT <<< "$s"
  [ ! -e $OUT ] || { echo "ERROR $OUT exists"; exit 1; }
  bash $SC/fig5_runs.sh $SIM/outputs/$CID.class_winners.impg_similarity.tsv.gz $CID $FAI $OUT
  log "$CID runs by category (runs, bp): $(awk -F'\t' 'NR > 1 {n[$NF]++; b[$NF] += $10} END {for (c in n) printf "%s %d %d; ", c, n[c], b[c]}' $OUT/$CID.whole_genome_ribbon_runs.tsv)"
done
log DONE
