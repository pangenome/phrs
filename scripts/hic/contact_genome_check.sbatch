#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 48
#SBATCH --mem=40G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# usage: SCRIPTS=DIR ENDS=ENDS_FA_GZ sbatch contact_genome_check.sbatch GENOME_FA[.gz] CHECK_TSV OUT_CHECK_TSV READS_TSV_GZ [READS_TSV_GZ ...]
# with CERTAIN_OF=TSV the search is without homopolymer lengths in the reads and in the genome (see contact_genome_check.py)
set -euxo pipefail
G=$1; K=$2; O=$3; shift 3; T=${SCRIPTS:?}; PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3; F=$(echo $@ | tr ' ' ,); date; hostname; [ ! -e $O ]; mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/cgc.XXXX); trap 'rm -rf $W' EXIT
$PY $T/contact_genome_check.py reads $F $K $W/reads.tsv; zcat -f $G ${ENDS:?} | if [ -n "${CERTAIN_OF:-}" ]; then perl -ne 'if (/^>/) {$p = ""; print; next} chomp; $_ = uc; s/^$p+// if $p; tr/A-Z//s; $p = substr($_, -1) if length; print "$_\n"'; else cat; fi | $T/genome_edits $W/reads.tsv $SLURM_CPUS_PER_TASK > $W/edits.tsv; date; wc -l $W/edits.tsv
$PY $T/contact_genome_check.py join $F $K $W/edits.tsv $W/o.tsv; cp $W/o.tsv $O.part; mv $O.part $O; date; echo done
