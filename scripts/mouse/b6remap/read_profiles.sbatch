#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 12
#SBATCH --mem=40G
#SBATCH -t 6:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus08,tux05
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap/logs/%x.%j.log
# Error profiles of the real mouse Hi-C reads for the simulation without contacts, as make_profiles.sbatch --assay hic does for the human reads: every K-th pair along the whole run, mapped to the haploid
# reference with the bowtie2 options of the maps, then scripts/hic/read_profile.py hic. SRR12376887 comes from the copy of 2026-12-18, because mate 2 of the first download has an unreadable block. usage: sbatch -J prof_SRR read_profiles.sbatch SRR EVERY OUT_DIR
set -euxo pipefail
S=$1; K=$2; O=$3/$S; [ ! -e $O.tsv.gz ]; mkdir -p $3; export LC_ALL=C; F=/moosefs/guarracino/HPRCv2/data/mouse_T2T/hic; [ $S != SRR12376887 ] || F=$F/sra_redump_2026-12-18; R=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap; Q=/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33
IMG=/moosefs/guarracino/sifs/hicpro-latest.simg; W=/scratch/$USER/tmp/phrs/prof.$SLURM_JOB_ID; mkdir -p $W; trap 'rm -rf $W' EXIT; date; hostname
for m in 1 2; do ( gzip -dc $F/${S}_$m.fastq.gz | awk -v k=$K 'NR % 4 == 1 {r++; keep = (r % k == 0)} keep {print (NR % 4 == 1 ? "@f1_" r : $0)} END {print r > "'$W/n$m'"}' > $W/r$m.fq ) & done; wait
echo "run $S reads $(cat $W/n1) $(cat $W/n2), kept $(( $(wc -l < $W/r1.fq) / 4 )) $(( $(wc -l < $W/r2.fq) / 4 ))"; [ $(cat $W/n1) = $(cat $W/n2) ]; date; cp $R/index_b6xym/mouse_b6xym*.bt2 $W/
for m in 1 2; do singularity exec --bind $W $IMG /usr/local/anaconda/envs/HiC-Pro_v3.0.0/bin/bowtie2 --very-sensitive-local -L 30 --score-min G,20,8 --local --reorder -p 12 -x $W/mouse_b6xym -U $W/r$m.fq -S $W/r$m.sam; done; date
/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3 $Q/read_profile.py hic $W/r1.sam $W/r2.sam $W/p.tsv.gz
for m in 1 2; do grep -v '^@' $W/r$m.sam | awk -v s=$S -v m=$m '$3 != "*" {q = ($5 >= 30 ? "30+" : $5 >= 20 ? "20-29" : $5 >= 10 ? "10-19" : $5 >= 2 ? "2-9" : "0-1"); n[q]++; for (i = 12; i <= NF; i++) if ($i ~ /^XM:i:/) x[q] += substr($i, 6)} END {for (q in n) print "mapq", s, "mate", m, q, n[q], "mismatches per read", x[q] / n[q]}'; done
cp $W/p.tsv.gz $O.tsv.gz.part; mv $O.tsv.gz.part $O.tsv.gz; ls -la $O.tsv.gz; date; echo done
