#!/bin/bash
#SBATCH -p workers,tux
#SBATCH --exclude=octopus02
# contact_genome_check.py for several sets of contacts at once, with the search on the genome split in small jobs. Folder of this script (DIR) holds contact_genome_check.py and genome_edits
# SETS_TSV without header: genome (hg002, chm13, mouse), name, check table, read tables (comma list), size of the random subset or 0
#   sbatch -c 4 --mem=40G -t 1:00:00 contact_genome_split.sbatch prep DIR SETS_TSV OUT                     OUT/NAME.reads.tsv and OUT/GENOME.reads.tsv (all the sets of a genome, ids NAME:i, ordered by the edits allowed)
#   sbatch -c 8 --mem=16G -t 4:00:00 -a 0-(N-1) contact_genome_split.sbatch edits DIR GENOME OUT N GENOME_FA_GZ ENDS_FA_GZ     every N-th monomer on the genome and on the chromosome ends
#   sbatch -c 4 --mem=40G -t 1:00:00 contact_genome_split.sbatch join DIR SETS_TSV OUT GENOME N [GENOME N ..]      OUT/NAME.wgh.tsv
set -euxo pipefail
PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3; STEP=$1; DIR=$2; W=/scratch/$USER/tmp/phrs/cgs.$SLURM_JOB_ID; mkdir -p $W; trap 'rm -r $W' EXIT; date; hostname
if [ $STEP = prep ]; then
    while IFS=$'\t' read -r g n k r s; do SUBSET=$s $PY -B $DIR/contact_genome_check.py reads $r $k $4/$n.reads.tsv < /dev/null; sed "s/^/$n:/" $4/$n.reads.tsv >> $W/$g; done < $3
    for g in $(cut -f1 $3 | sort -u); do sort -S 4G -k3,3n -s $W/$g > $4/$g.reads.tsv; wc -l $4/$g.reads.tsv; done
elif [ $STEP = edits ]; then
    i=$SLURM_ARRAY_TASK_ID; awk -v n=$5 -v i=$i 'NR % n == i' $4/$3.reads.tsv > $W/reads.tsv; wc -l $W/reads.tsv
    zcat -f $6 $7 | $DIR/genome_edits $W/reads.tsv $SLURM_CPUS_PER_TASK 2> $W/log | gzip > $W/e.gz; tail -2 $W/log; cp $W/e.gz $4/$3.edits.$i.gz.part; mv $4/$3.edits.$i.gz.part $4/$3.edits.$i.gz
else
    g=(${@:5}); for ((i = 0; i < ${#g[@]}; i += 2)); do [ $(ls $4/${g[i]}.edits.*.gz | wc -l) = ${g[i + 1]} ]; done
    while IFS=$'\t' read -r g n k r s; do zcat $4/$g.edits.*.gz | awk -v s=$n: 'index($0, s) == 1 {print substr($0, length(s) + 1)}' > $W/edits.tsv; wc -l $W/edits.tsv; SUBSET=$s $PY -B $DIR/contact_genome_check.py join $r $k $W/edits.tsv $W/o.tsv < /dev/null; cp $W/o.tsv $4/$n.wgh.tsv; done < $3
fi
date; echo done
