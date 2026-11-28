#!/bin/bash
#SBATCH -p allnodes
#SBATCH -c 4
#SBATCH --mem=96G
#SBATCH -t 6:00:00
# Graph node at each Fig. 2a label position (gene start on the CHM13 PHR path, CHM13v2.0 RefSeq Liftoff v5.2), with
# odgi position, on one graph, so the labels follow the genes instead of hand-placed layout coordinates.
# usage: sbatch fig2a_label_nodes.sbatch GRAPH.og TARGETS_TSV (label, path, 0-based offset) OUT_TSV
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
G=$1; T=$2; O=$3
OD=/moosefs/guarracino/pggb_wfmash023/smoothxg/deps/odgi/bin/odgi
echo "[$(date -Is)] host $(hostname); odgi $($OD version 2>&1 | head -1); graph $G"
cut -f2,3 $T | awk -F'\t' '{print $1","$2",+"}' > $O.query
$OD position -i $G -F $O.query -v -t 1 > $O.raw  # one thread keeps the input order
[ $(grep -vc "^#" $O.raw) -eq $(wc -l < $T) ] && diff <(cut -f1 <(grep -v "^#" $O.raw)) <(cut -f2,3 $T | awk -F"\t" "{print \$1\",\"\$2\",+\"}") || { echo "ERROR odgi position output does not follow the input order"; exit 1; }
paste $T <(grep -v '^#' $O.raw) > $O
cat $O
echo "[$(date -Is)] done"
