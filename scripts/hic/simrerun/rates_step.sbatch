#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 2
#SBATCH -t 02:00:00
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# Step S4 of the R1-M4 simulation chain (code.md line 1557, run on the login node on 2026-11-26): placement rates by MAPQ
# of the clean Hi-C null simulations, sim_hic_rates.v2.py SIM/sim.allValidPairs SIM/eval.reads.tsv SIM/rates_by_mapq.tsv,
# for SIM in null_pk40 and chm13_null_pk40 of the run directory X. Here a batch job, so that the reads of the pairs
# files stay off the login node.
# usage: sbatch rates_step.sbatch X
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
X=$1; P=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3
echo "[$(date -Is)] host $(hostname); X $X; sim_hic_rates.v2.py md5 $(md5sum < $X/sim_hic_rates.v2.py | cut -c1-32)"
cd $X
for d in null_pk40 chm13_null_pk40; do
  [ -e $d/rates_by_mapq.tsv ] && { echo "ERROR $d/rates_by_mapq.tsv exists"; exit 1; }
  $P sim_hic_rates.v2.py $d/sim.allValidPairs $d/eval.reads.tsv $d/rates_by_mapq.tsv
  echo "[$(date -Is)] $d/rates_by_mapq.tsv: $(( $(wc -l < $d/rates_by_mapq.tsv) - 1 )) rows"
done
echo "[$(date -Is)] done"
