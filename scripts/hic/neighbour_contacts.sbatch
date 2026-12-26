#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 12
#SBATCH --mem=32G
#SBATCH -t 8:00:00
#SBATCH --exclude=octopus02,octopus07
# Second part of neighbour_contacts.py for one genome: the mates of READS_TSV_GZ (hic_contact_reads.sbatch real with OTHER_CHROMOSOMES=1) are searched on the chromosome ends, those of the contacts that can still have one place on all
# sequences of the genome, then one line per contact. Folder DIR: neighbour_contacts.py, contact_copies.py, genome_edits (genome_fast.sh under this name, with genome_seeds and genome_edits.exhaustive)
# usage: sbatch neighbour_contacts.sbatch DIR READS_TSV_GZ WINDOWS_TSV GENOME_FA_GZ OUT_TSV
set -euxo pipefail
PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3; W=/scratch/$USER/tmp/phrs/nbc.$SLURM_JOB_ID; mkdir -p $W; touch $W/log; trap 'rc=$?; [ $rc = 0 ] || cat $W/log; rm -r $W' EXIT; date; hostname
zcat -f $4 | $PY -B $1/neighbour_contacts.py ends $3 > $W/ends.fa; $PY -B $1/neighbour_contacts.py reads $2 $W/r.tsv < /dev/null; sort -S 4G -k3,3n -s $W/r.tsv > $W/reads.tsv; date
$1/genome_edits $W/reads.tsv $SLURM_CPUS_PER_TASK < $W/ends.fa 2> $W/log | gzip > $W/e1.gz; tail -4 $W/log; date
$PY -B $1/neighbour_contacts.py reads $2 $W/r.tsv $W/e1.gz < /dev/null; sort -S 4G -k3,3n -s $W/r.tsv > $W/reads.tsv; date
zcat -f $4 | $1/genome_edits $W/reads.tsv $SLURM_CPUS_PER_TASK 2> $W/log | gzip > $W/e2.gz; tail -4 $W/log; date
$PY -B $1/neighbour_contacts.py table $2 $W/e1.gz,$W/e2.gz $3 $W/o.tsv < /dev/null; gzip -c $W/o.tsv > $5.part; mv $5.part $5; date; echo done
