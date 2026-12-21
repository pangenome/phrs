#!/bin/bash
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 12:00:00
# Share of simulated Hi-C reads placed in the PHR of another arm at MAPQ >= 0 1 2 5 10 20 30 on both reads (sim_hic_rates.v2.py, the script of
# the paper's rates_by_mapq.tsv), on one null simulation folder (sim.allValidPairs + eval.reads.tsv). Thresholds 0, 1, 2 must equal the folder's
# rates_by_mapq.tsv (checked).
# usage: sbatch mapq_sweep_rates.sbatch SIMDIR OUT_TSV
set -euxo pipefail
D=$1; O=$2; X=/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33; PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3
date; hostname; [ ! -e $O ] || { echo "ERROR $O exists"; exit 1; }
$PY $X/sim_hic_rates.v2.py $D/sim.allValidPairs $D/eval.reads.tsv $O.part --thresholds 0 1 2 5 10 20 30
cat $O.part
cmp <(head -4 $O.part) $D/rates_by_mapq.tsv && echo "thresholds 0 1 2 identical to $D/rates_by_mapq.tsv"
mv $O.part $O; date; echo done
