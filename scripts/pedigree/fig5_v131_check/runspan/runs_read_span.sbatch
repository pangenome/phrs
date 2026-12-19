#!/bin/bash
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 1-00:00:00
#SBATCH --exclude=octopus07
# usage: sbatch runs_read_span.sbatch RUNS_TSV OUT_TSV   (see runs_read_span.py)
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131
ST=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
echo "[$(date -Is)] host $(hostname), runs $1, out $2, samtools $($ST --version | head -1)"
python3 $D/v132/runspan/runs_read_span.py $1 $D $ST > $2.part
mv $2.part $2
echo "[$(date -Is)] done $2: $(( $(wc -l < $2) - 1 )) rows"
