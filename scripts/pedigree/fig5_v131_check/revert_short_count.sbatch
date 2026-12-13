#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 2:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11,tux05
#SBATCH -J rvscount
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/rvshort.%x.%j.log
# Illumina read counts per reverted difference from g1/revert_short/{contexts.tsv, SRR.hits} (revert_short_counts.py count).
# out: g1/revert_short/reverts_illumina_counts.tsv
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; O=g1/revert_short
echo "[$(date -Is)] start on $(hostname)"
python3 scripts_tmp/revert_short_counts.py count $O/contexts.tsv scripts_tmp/short_runs.tsv $O > $O/reverts_illumina_counts.tsv.tmp
mv $O/reverts_illumina_counts.tsv.tmp $O/reverts_illumina_counts.tsv; echo "[$(date -Is)] DONE $(($(wc -l < $O/reverts_illumina_counts.tsv) - 1)) differences"
