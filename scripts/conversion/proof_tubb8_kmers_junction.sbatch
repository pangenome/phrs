#!/bin/bash
#SBATCH -J proofjunc
#SBATCH -p workers
#SBATCH --exclude=octopus07
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH -t 02:00:00
# k-mers on the two sides of the HG01884 maternal 18p junction (contig 42,937 last 10p-type site, 43,069 first 18p-type site), for fragments that join them.
#   L_hg01884  canonical 31-mers of the maternal 18p, contig 42,357-42,967 (k-mers over the 10p-type sites 42,387-42,937), absent from every other 18p window
#   R_hg01884  contig 43,039-43,830 (k-mers over the 18p-type sites 43,069-43,800), absent from every 10p window
# and the 10p and 18p windows that carry them (proof_kmer_carriers.py). Output in OUT/kmers_v4 (kmers_v3 had L at 42,357-42,630 only, so a fragment needed an insert of 470 bp to join L and R).
# usage: sbatch -o OUT/logs/proof_kmers_junction.%j.log proof_tubb8_kmers_junction.sbatch
set -euxo pipefail
P=/moosefs/guarracino/HPRCv2/PHR_III; O=$P/conversion/proof_tubb8; S=$O/scripts; K=$O/kmers_v4
SAM=/gnu/store/02z0lccy5klz70a7z2d5fdaaljp3w3jz-samtools-1.19/bin/samtools; PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
W=/scratch/guarracino/tmp/phrs/proof_tubb8.junc.$SLURM_JOB_ID; mkdir -p "$W" "$K"; trap 'rm -rf "$W"' EXIT
echo "[$(date -Is)] start host $(hostname) job $SLURM_JOB_ID"; md5sum $S/junction_kmers.py $S/proof_kmer_carriers.py
FA=$P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz; KEEP=$P/pggb_final33/keep18794.txt; M18='HG01884#2#CM086429.1:4866-504865_chr18_parm'
grep -E '_chr10_parm$' $KEEP > $W/n10.txt; grep -E '_chr18_parm$' $KEEP > $W/n18.txt; grep -vxF "$M18" $W/n18.txt > $W/n18.no1884
$SAM faidx -n 1000000 $FA -r $W/n10.txt > $W/p10.fa; $SAM faidx -n 1000000 $FA -r $W/n18.txt > $W/p18.fa; cat $W/p10.fa $W/p18.fa > $W/p1018.fa; $SAM faidx $W/p1018.fa
echo "10p $(wc -l < $W/n10.txt) 18p $(wc -l < $W/n18.txt) windows in $(wc -l < $W/p1018.fa.fai) records"
qf() { $SAM faidx -n 1000000 $FA "$M18:$(($3 - 4866 + 1))-$(($4 - 4866 + 1))" | sed "1s/.*/>$1/"; }
qf q_L2 x 42357 42967 > $W/q_L.fa; qf q_R2 x 43039 43830 > $W/q_R.fa
J="$PY $S/junction_kmers.py specific"
$J --query-fasta $W/q_L.fa --exclude-fasta $W/p18.fa --exclude-names $W/n18.no1884 --out $K/L_hg01884.tsv 2> $W/L.err & p1=$!
$J --query-fasta $W/q_R.fa --exclude-fasta $W/p10.fa --exclude-names $W/n10.txt --out $K/R_hg01884.tsv 2> $W/R.err & p2=$!
wait $p1; wait $p2; cat $W/L.err $W/R.err; cp $W/L.err $K/L_hg01884.log; cp $W/R.err $K/R_hg01884.log
$PY $S/proof_kmer_carriers.py --jobs $SLURM_CPUS_PER_TASK --fasta $W/p1018.fa --set L=$K/L_hg01884.tsv --set R=$K/R_hg01884.tsv --out-flank $K/carriers_1018.flank.tsv --out-kmer $K/carriers_1018.kmer.tsv
echo "[$(date -Is)] done"
