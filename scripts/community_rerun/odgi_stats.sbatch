#!/bin/bash
#SBATCH -c 4
#SBATCH --mem=64G
#SBATCH -t 2:00:00
#SBATCH --exclude=octopus07
# odgi stats -S (length, nodes, edges, paths, steps) of a graph, with the odgi of the paper's pggb build, to compare
# the rebuilt graph with the paper's on the same command. usage: sbatch odgi_stats.sbatch GRAPH.og
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
O=/moosefs/guarracino/pggb_wfmash023/smoothxg/deps/odgi/bin/odgi
echo "[$(date -Is)] host $(hostname); odgi $($O version 2>&1 | head -1); graph $1 ($(stat -c %s $1) bytes)"
$O stats -i $1 -S -t 4
echo "[$(date -Is)] done"
