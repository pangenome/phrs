#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 48
#SBATCH --mem=40G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# usage: SCRIPTS=DIR sbatch contact_monomers.sbatch GENOME_FA_GZ READS_TSV_GZ DOMAINS_TSV EXT_FASTA_GZ OUT_TSV   (contact_monomers.py and genome_edits)
set -euxo pipefail
G=$1; R=$2; D=$3; X=$4; O=$5; T=${SCRIPTS:?}; PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3; date; hostname; [ ! -e $O ]; mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/cmo.XXXX); trap 'rm -rf $W' EXIT
$PY $T/contact_monomers.py reads $R $D $X $W/m.tsv $W/reads.tsv; zcat -f $G | $T/genome_edits $W/reads.tsv $SLURM_CPUS_PER_TASK > $W/edits.tsv; date; wc -l $W/edits.tsv
$PY $T/contact_monomers.py join $W/m.tsv $W/edits.tsv $W/o.tsv; cp $W/o.tsv $O.part; mv $O.part $O; date; echo done
