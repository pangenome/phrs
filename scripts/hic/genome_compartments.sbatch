#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 2
#SBATCH -t 2:00:00
#SBATCH --exclude=octopus02
# covariates of a genome from its own Hi-C map, one chromosome in memory at a time: genome_compartments.sbatch GENOME DIR [KNOWN_BEDGRAPH, only compares with the output of hicPCA]. DIR holds the programs of this folder and takes the output
set -euxo pipefail
G=$1; O=$2; P=/moosefs/guarracino/HPRCv2/PHR_III; HC=$P/HiC/$G; RM=$P/hprc_repeatmasker; CALLS=$P/flank5mb/check/out/w500final33.f773342.calls.tsv; export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3; date; hostname; [ ! -e $O/$G.e1.bedgraph ]
[ -s $O/$G.domains.tsv ] || $PY -B $O/genome_domains.py $CALLS $G $HC/contig_rename.tsv $HC/$G.fa.gz.fai $O/$G.domains.tsv
/moosefs/guarracino/condatools/hicexplorer/3.7.4/bin/python3 -B $O/compartments_by_chromosome.py $HC/hicpro_output/cool/$G.mcool 100000 $O/$G.domains.tsv $O/$G.part ${3:-}; mv $O/$G.part $O/$G.e1.bedgraph; date
[ -n "${3:-}" ] || $PY -B $O/arm_covariates.py $O/$G.domains.tsv $O/$G.e1.bedgraph $HC/$G.fa.gz $RM/chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed.gz $O/$G.part.tsv --rename $HC/contig_rename.tsv --rep-calls $CALLS --rep-dir $RM --rep-samples HG00097 HG00099 HG00126 HG00128 HG00133 HG00140 HG00146 HG00232 HG00235 HG00253 HG00272 HG00280
date; echo done
