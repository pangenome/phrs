#!/bin/bash
# Communities on the final 500 kb graph (33 ends excluded, wfmash -F 0.01): graph_communities.sbatch with the number of
# sequences read from the PHR FASTA index. usage: sbatch comm_final33.sbatch PGGB_DIR FAI SCRIPTS_DIR OUT_DIR
set -euxo pipefail
G=$1; FAI=$2; SD=$3; O=$4
SIM=$(ls $G/*.smooth.final.similarity.tsv.gz); [ $(echo "$SIM" | wc -l) -eq 1 ] || { echo "ERROR expected one similarity table in $G"; exit 1; }
N=$(wc -l < $FAI); echo "[$(date -Is)] sim $SIM, $N sequences"
bash $SD/graph_communities.sbatch --sim $SIM --n $N --scripts $SD --out $O
