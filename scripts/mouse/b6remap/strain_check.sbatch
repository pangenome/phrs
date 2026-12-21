#!/bin/bash
#SBATCH -J strain_check
#SBATCH -p workers,tux
#SBATCH -c 32
#SBATCH --mem=64G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap/logs/%x.%j.log
# Genotype check of the Zuo 2021 Hi-C reads: the first 1,000,000 R1 reads of each of the 8 runs mapped single-end to the combined B6+CAST index
# with the HiC-Pro step-1 options of the paper run; reads placed with MAPQ >= 30 are counted on B6 (_PATERNAL) and CAST (_MATERNAL) sequences.
# Pure inbred B6: CAST share of uniquely placed reads near 0. B6 x CAST F1: near one half. Wall time per run is logged as the remap benchmark.
set -euxo pipefail
date; hostname
IMG=/moosefs/guarracino/sifs/hicpro-latest.simg; E=/usr/local/anaconda/envs/HiC-Pro_v3.0.0/bin  # the HiC-Pro image of the paper run (Bowtie2 2.3.5.1)
bt() { singularity exec --bind /scratch,/moosefs $IMG $E/bowtie2 "$@"; }; stl() { singularity exec --bind /scratch,/moosefs $IMG $E/samtools "$@"; }; bt --version | head -1; stl --version | head -1
H=/moosefs/guarracino/HPRCv2/data/mouse_T2T/hic; IDX=$H/hicpro/bowtie2_index/mouse_diploid; O=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap
W=/scratch/guarracino/tmp/phrs/strain.${SLURM_JOB_ID}; mkdir -p $W; trap 'rm -rf $W' EXIT
printf "run\treads\tmapped\tmapq30\tmapq30_B6\tmapq30_CAST\tCAST_share\tseconds\n" > $O/strain_check.tsv
for r in SRR12376885 SRR12376886 SRR12376887 SRR12376888 SRR12376889 SRR12376890 SRR12376891 SRR12376892; do
  zcat $H/${r}_1.fastq.gz | head -n 4000000 > $W/r.fq || test $? -eq 141
  n=$(( $(wc -l < $W/r.fq) / 4 )); t0=$(date +%s)
  bt --very-sensitive-local -L 30 --score-min G,20,8 --local --reorder -p 32 -x $IDX -U $W/r.fq 2> $W/bt.log | stl view -F 2308 - | cut -f3,5 > $W/hits.tsv
  t=$(( $(date +%s) - t0 )); cat $W/bt.log
  awk -F'\t' -v r=$r -v n=$n -v t=$t '{m++} $2>=30 {u++; if ($1 ~ /_PATERNAL$/) b++; else if ($1 ~ /_MATERNAL$/) c++; else {print "FATAL unknown sequence " $1 > "/dev/stderr"; exit 1}} END {printf "%s\t%d\t%d\t%d\t%d\t%d\t%.5f\t%d\n", r, n, m, u, b, c, c/u, t}' $W/hits.tsv >> $O/strain_check.tsv
  tail -1 $O/strain_check.tsv
done
date; echo done
