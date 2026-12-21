#!/bin/bash
#SBATCH -J b6_index
#SBATCH -p workers,tux
#SBATCH -c 32
#SBATCH --mem=96G
#SBATCH -t 24:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap/logs/%x.%j.log
# Haploid B6 reference for the remap: B6.PanSN.fa (Francis 2025, GCA_964188535) with sequences renamed B6#1#X or X -> X_PATERNAL, the names
# and lengths the B6 half of the combined HiC-Pro reference uses (checked against hicpro/chrom.sizes; the job fails if they differ).
set -euxo pipefail
date; hostname
IMG=/moosefs/guarracino/sifs/hicpro-latest.simg; E=/usr/local/anaconda/envs/HiC-Pro_v3.0.0/bin  # tools of the HiC-Pro image of the paper run
run() { singularity exec --bind /scratch,/moosefs $IMG /bin/bash -c "export PATH=$E:\$PATH; $*"; }  # PATH as in the paper run: bowtie2-build needs the image python
M=/moosefs/guarracino/HPRCv2/data/mouse_T2T; O=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap/index
W=/scratch/guarracino/tmp/phrs/b6idx.${SLURM_JOB_ID}; mkdir -p $W $O; trap 'rm -rf $W' EXIT
sed -E 's/^>(B6#1#)?([^ \t]+).*$/>\2_PATERNAL/' $M/B6.PanSN.fa > $W/mouse_b6.fa; run samtools faidx $W/mouse_b6.fa
cut -f1,2 $W/mouse_b6.fa.fai | sort > $W/new.sizes; grep "_PATERNAL" $M/hic/hicpro/chrom.sizes | sort > $W/old.sizes
cmp $W/new.sizes $W/old.sizes; echo "names and lengths equal to the B6 half of the combined reference: $(wc -l < $W/new.sizes) sequences"
run bowtie2-build --threads 32 $W/mouse_b6.fa $W/mouse_b6 > $O/build.log 2>&1; tail -2 $O/build.log
cp $W/mouse_b6.* $W/new.sizes $O/; cut -f1,2 $W/mouse_b6.fa.fai > $O/chrom.sizes; md5sum $O/mouse_b6.fa $O/mouse_b6.*bt2* > $O/md5.txt; cat $O/md5.txt
date; echo done
