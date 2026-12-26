#!/bin/bash
#SBATCH -J comm_without
#SBATCH -p allnodes
#SBATCH -c 48
#SBATCH -t 1-00:00:00
#SBATCH -x octopus02,octopus05,octopus07
# Communities of the final graph without some flanks: we drop their rows and columns from the odgi similarity table (the graph is not rebuilt) and run graph_communities.sbatch on the rest.
# usage: sbatch -o LOG graph_communities_without.sbatch FLANKS_TXT GRAPH_FOLDER SCRIPT_FOLDER OUT_FOLDER      (FLANKS_TXT: one flank name per line, GRAPH_FOLDER: pggb_final33)
set -euxo pipefail
L=$1; G=$2; C=$3; O=$4; W=/scratch/guarracino/tmp/phrs/commw.$SLURM_JOB_ID; mkdir -p $W; trap 'rm -r $W' EXIT; date; hostname; export PATH=/gnu/store/0fg447ng3a9rp1xiazisipcgaxmcx3pl-pigz-2.7/bin:$PATH
S=$(ls $G/pggb/*.smooth.final.similarity.tsv.gz); I=$G/hprcv2.1Mb.telo_trimmed.p95.id95.final33.fa.gz.fai
awk 'NR == FNR {split($1, a, ":"); w[a[1] "\t" substr($1, length($1) - 3, 1)]; next} {n = $1; split(n, a, ":"); if ((a[1] "\t" substr(n, length(n) - 3, 1)) in w) print n}' $L $I > $W/drop; cat $W/drop; n=$(wc -l < $I); m=$(wc -l < $W/drop); echo "$n sequences, $m dropped"
pigz -dc -p 8 $S | awk -F'\t' 'NR == FNR {w[$1]; next} FNR == 1 || !(($1 in w) || ($2 in w))' $W/drop - | pigz -1 -p 24 > $W/sim.tsv.gz; ls -la $W
bash $C/graph_communities.sbatch --sim $W/sim.tsv.gz --n $((n - m)) --scripts $C --out $W/out; mkdir -p $O; cp $W/out/*.tsv $O/; ls -la $O; date
