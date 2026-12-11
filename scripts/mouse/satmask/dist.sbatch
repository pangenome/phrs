#!/bin/bash
#SBATCH -J satmask_dist
#SBATCH -p allnodes
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 02:00:00
#SBATCH -w octopus02
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask/logs/%x.%j.log
# call.sbatch step 8 alone (arm-level distance matrix, detect_communities.R) for a call whose step 8 failed on guix shell.
# usage: sbatch dist.sbatch CALL_OUTDIR   (needs CALL_OUTDIR/pggb/*.similarity.tsv.gz, refuses an existing distance matrix)
set -euxo pipefail
O=$1; DB=/moosefs/guarracino/HPRCv2; . $DB/PHR_III/mouse_T2T/satmask/bin/satmask_env.sh
date; hostname
[ ! -e $O/mouse.dist_matrix.tsv ] || { echo "ERROR $O/mouse.dist_matrix.tsv exists"; exit 1; }
s=$(ls $O/pggb/*.similarity.tsv.gz); [ $(echo "$s" | wc -l) -eq 1 ]; echo "similarity $s, pairs $(zcat $s | wc -l)"
rscript $DB/scripts/community/detect_communities.R --similarity $s --organism mouse --level arm --output-prefix $O/mouse > $O/detect_communities.log 2>&1
tail -5 $O/detect_communities.log; head -3 $O/mouse.dist_matrix.tsv | cut -c1-200; ls -la $O; date; echo done
