#!/bin/bash
#SBATCH -J strain_check2
#SBATCH -p workers,tux
#SBATCH -c 32
#SBATCH --mem=64G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap/logs/%x.%j.log
# Genotype check, part 2: per uniquely placed read (MAPQ >= 30) its sequence, position, MAPQ, alignment score AS and second-best score XS, to tell CAST-specific sequence (no B6 counterpart) from CAST alleles (B6 counterpart scoring lower).
set -euxo pipefail
date; hostname
IMG=/moosefs/guarracino/sifs/hicpro-latest.simg; E=/usr/local/anaconda/envs/HiC-Pro_v3.0.0/bin  # the HiC-Pro image of the paper run (Bowtie2 2.3.5.1)
bt() { singularity exec --bind /scratch,/moosefs $IMG $E/bowtie2 "$@"; }; stl() { singularity exec --bind /scratch,/moosefs $IMG $E/samtools "$@"; }; bt --version | head -1; stl --version | head -1
H=/moosefs/guarracino/HPRCv2/data/mouse_T2T/hic; IDX=$H/hicpro/bowtie2_index/mouse_diploid; O=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap
W=/scratch/guarracino/tmp/phrs/strain.${SLURM_JOB_ID}; mkdir -p $W; trap 'rm -rf $W' EXIT
for r in SRR12376885 SRR12376886 SRR12376887 SRR12376888 SRR12376889 SRR12376890 SRR12376891 SRR12376892; do
  zcat $H/${r}_1.fastq.gz | head -n 4000000 > $W/r.fq || test $? -eq 141
  n=$(( $(wc -l < $W/r.fq) / 4 )); t0=$(date +%s)
  bt --very-sensitive-local -L 30 --score-min G,20,8 --local --reorder -p 32 -x $IDX -U $W/r.fq 2> $W/bt.log | stl view -F 2308 -q 30 - | awk -F"\t" -v OFS="\t" "{as=\"NA\"; xs=\"NA\"; for(i=12;i<=NF;i++){if(\$i~/^AS:i:/)as=substr(\$i,6); if(\$i~/^XS:i:/)xs=substr(\$i,6)}; print \$3,\$4,\$5,as,xs}" | gzip > $O/strain_hits.$r.tsv.gz
  t=$(( $(date +%s) - t0 )); cat $W/bt.log
done
date; echo done
