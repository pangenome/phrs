#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 16
#SBATCH --mem=45G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# contact_reads.py on one part of the real reads (reads with number % PARTS = PART), digested and mapped as in the paper (see make_profiles.sbatch).
# PART can be a list (1,2,3): the file is read once and goes through pipes to the parts, which run side by side (pore-c-py digest works on one core), and % in OUT becomes the number of the part.
# With PROG=monomer_table.py the table of all mapped monomers instead of the contact reads. usage: sbatch contact_reads.sbatch porec|cifi FILE PARTS PART OUT_TSV_GZ DOMAINS_TSV [FIRST_N_READS, for a test]
set -euxo pipefail
AS=$1; F=$2; K=$3; I=$4; O=$5; DM=$6; H=${7:-0}; T=${SCRIPTS:?}; export PATH=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin:$PATH; G=/moosefs/guarracino/HPRCv2/PHR_III/HiC/HG002/HG002.fa.gz; date; hostname
case $AS in porec) EZ=NlaIII; PR=map-ont;; cifi) EZ=DpnII; PR=map-hifi;; *) echo "ERROR assay $AS"; exit 2;; esac
[ ! -e $O ]; mkdir -p $(dirname $O) /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/cr.XXXX); trap 'rm -rf $W' EXIT
printf '@r\nA\n+\nI\n' > $W/head.fq; for i in ${I//,/ }; do mkfifo $W/in.$i.fq; done  # head.fq: digest takes the header from a file when the reads come from a pipe
N=$(tr , '\n' <<< $I | wc -l); one () {
  pore-c-py digest $EZ --header $W/head.fq --threads 4 --max_monomers 250 < $W/in.$1.fq 2> $W/digest.$1.log | samtools fastq -T '*' | minimap2 -ay -t $((SLURM_CPUS_PER_TASK / N)) -x $PR --cap-kalloc 100m --cap-sw-mem 50m $G - 2> $W/mm2.$1.log | python3 $T/${PROG:-contact_reads.py} - $DM $W/o.$1.tsv.gz
  grep Found $W/digest.$1.log; tail -n 3 $W/mm2.$1.log; o=${O/\%/$1}; [ ! -e $o ]; cp $W/o.$1.tsv.gz $o.part; [ "$(stat -c %s $o.part)" = "$(stat -c %s $W/o.$1.tsv.gz)" ]; mv $o.part $o; }
for i in ${I//,/ }; do one $i & P+=($!); done
case $F in *.bam) samtools fastq -@ 4 $F;; *) zcat $F;; esac 2> $W/fq.log | awk -v k=$K -v l=$I -v h=$H -v w=$W 'BEGIN {split(l, p, ","); for (i in p) want[p[i]]} NR % 4 == 1 {r++; q = r % k; keep = (q in want); if (h && r > h) exit} keep {if (NR % 4 == 1) {print "@r" r > (w "/in." q ".fq"); n[q]++} else print > (w "/in." q ".fq")} END {for (q in n) print "reads " r ", part " q ", kept " n[q] > "/dev/stderr"}' || [ $H -gt 0 ]
date; for x in ${P[@]}; do wait $x; done; date; echo done
