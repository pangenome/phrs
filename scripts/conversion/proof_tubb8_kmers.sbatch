#!/bin/bash
#SBATCH -J proofkmer
#SBATCH -p workers
#SBATCH --exclude=octopus07
#SBATCH -c 16
#SBATCH --mem=48G
#SBATCH -t 06:00:00
# k-mer sets of the two TUBB8 conversion cases and the flanks that carry them (paper paragraph "Gene conversion").
# Canonical 31-mers (junction_kmers.py specific) of
#   spec_hg01884  HG01884 maternal 18p, contig 38,000-48,000, absent from every other 10p and 18p window of the final set
#   L_hg01884     contig 42,387-42,600 (10p-type side of the junction), absent from every other 18p window
#   R_hg01884     contig 43,069-43,800 (18p-type side), absent from every 10p window
#   A_hg03239     HG03239 maternal 10p, contig 52,440-52,560 (tract), absent from every other 10p window
#   B_hg03239     HG03239 maternal 10p, contig 52,000-52,440 and 52,660-53,100 (10p-type flanks), absent from every 18p window
# then proof_kmer_carriers.py on all 18,794 flanks (A, spec) and on the 10p and 18p flanks (all sets).
# usage: sbatch -o OUT/logs/proof_kmers.%j.log proof_tubb8_kmers.sbatch
set -euxo pipefail
P=/moosefs/guarracino/HPRCv2/PHR_III; O=$P/conversion/proof_tubb8; S=$O/scripts; K=$O/kmers_v2
SAM=/gnu/store/02z0lccy5klz70a7z2d5fdaaljp3w3jz-samtools-1.19/bin/samtools; PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
W=/scratch/guarracino/tmp/phrs/proof_tubb8.kmers.$SLURM_JOB_ID; mkdir -p "$W" "$K"; trap 'rm -rf "$W"' EXIT
echo "[$(date -Is)] start host $(hostname) job $SLURM_JOB_ID"; df -h /scratch | tail -1; $PY --version; md5sum $S/junction_kmers.py $S/proof_kmer_carriers.py
KEEP=$P/pggb_final33/keep18794.txt; [ "$(wc -l < $KEEP)" -eq 18794 ]
$SAM faidx -n 1000000 $P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz -r $KEEP > $W/flanks.fa; $SAM faidx $W/flanks.fa
[ "$(wc -l < $W/flanks.fa.fai)" -eq 18794 ]
grep -E '_chr10_parm$' $KEEP > $W/n10.txt; grep -E '_chr18_parm$' $KEEP > $W/n18.txt; echo "10p windows $(wc -l < $W/n10.txt), 18p windows $(wc -l < $W/n18.txt)"
$SAM faidx -n 1000000 $W/flanks.fa -r $W/n10.txt > $W/p10.fa; $SAM faidx -n 1000000 $W/flanks.fa -r $W/n18.txt > $W/p18.fa
M18='HG01884#2#CM086429.1:4866-504865_chr18_parm'; M10='HG03239#2#CM088765.1:12821-512820_chr10_parm'
grep -vxF "$M18" $W/n18.txt > $W/n18.no1884; cat $W/n10.txt $W/n18.no1884 > $W/n1018.no1884; grep -vxF "$M10" $W/n10.txt > $W/n10.no3239
# query FASTA: label, flank, window start, contig start, contig end (1-based)
qf() { $SAM faidx -n 1000000 $W/flanks.fa "$2:$(($4 - $3 + 1))-$(($5 - $3 + 1))" | sed "1s/.*/>$1/"; }
qf q_spec "$M18" 4866 38000 48000 > $W/q_spec.fa; qf q_L "$M18" 4866 42387 42600 > $W/q_L.fa; qf q_R "$M18" 4866 43069 43800 > $W/q_R.fa
qf q_A "$M10" 12821 52440 52560 > $W/q_A.fa; { qf q_B1 "$M10" 12821 52000 52440; qf q_B2 "$M10" 12821 52660 53100; } > $W/q_B.fa
grep -v '>' $W/q_spec.fa | tr -d '\n' | wc -c; grep -v '>' $W/q_A.fa | tr -d '\n' | wc -c
J="$PY $S/junction_kmers.py specific"
$J --query-fasta $W/q_spec.fa --exclude-fasta $W/p10.fa $W/p18.fa --exclude-names $W/n1018.no1884 --out $K/spec_hg01884.tsv 2> $W/spec.err & p1=$!
$J --query-fasta $W/q_L.fa --exclude-fasta $W/p18.fa --exclude-names $W/n18.no1884 --out $K/L_hg01884.tsv 2> $W/L.err & p2=$!
$J --query-fasta $W/q_R.fa --exclude-fasta $W/p10.fa --exclude-names $W/n10.txt --out $K/R_hg01884.tsv 2> $W/R.err & p3=$!
$J --query-fasta $W/q_A.fa --exclude-fasta $W/p10.fa --exclude-names $W/n10.no3239 --out $K/A_hg03239.tsv 2> $W/A.err & p4=$!
$J --query-fasta $W/q_B.fa --exclude-fasta $W/p18.fa --exclude-names $W/n18.txt --out $K/B_hg03239.tsv 2> $W/B.err & p5=$!
for p in $p1 $p2 $p3 $p4 $p5; do wait $p; done
cat $W/spec.err $W/L.err $W/R.err $W/A.err $W/B.err; cp $W/spec.err $K/spec_hg01884.log; cp $W/L.err $K/L_hg01884.log; cp $W/R.err $K/R_hg01884.log; cp $W/A.err $K/A_hg03239.log; cp $W/B.err $K/B_hg03239.log
wc -l $K/*.tsv
C="$PY $S/proof_kmer_carriers.py --jobs $SLURM_CPUS_PER_TASK"
$C --fasta $W/flanks.fa --set A=$K/A_hg03239.tsv --set spec=$K/spec_hg01884.tsv --out-flank $K/carriers_all.flank.tsv --out-kmer $K/carriers_all.kmer.tsv
$C --fasta $W/flanks.fa --arms chr10_p,chr18_p --set A=$K/A_hg03239.tsv --set B=$K/B_hg03239.tsv --set L=$K/L_hg01884.tsv --set R=$K/R_hg01884.tsv --set spec=$K/spec_hg01884.tsv --out-flank $K/carriers_1018.flank.tsv --out-kmer $K/carriers_1018.kmer.tsv
echo "[$(date -Is)] done"
