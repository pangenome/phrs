#!/bin/bash
#SBATCH -J b6xym_index
#SBATCH -p workers,tux
#SBATCH -c 32
#SBATCH --mem=96G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap/logs/%x.%j.log
# Haploid C57BL/6J reference for the remap (user 2026-12-21): B6.PanSN.fa (Keane C57BL_6J_T2T_v1, GCA_964188535, chr1-19 + 218 unplaced,
# no X/Y) renamed X -> X_PATERNAL as in the combined HiC-Pro reference, plus ChrX, ChrY and ChrM of mhaESC v1.1 (mhaESC_v1.1.XYM.fa.gz, ChrM added on user request 2026-12-21 so that mitochondrial reads stay on chrM; extracted on
# ISAAC from t2t-mouse/assemblies/mhaESC_v1.1.pansn.fa.gz; sequence md5 chrX 67df505bd4066a1a1297f665a5fe4f16, chrY 12f254ed8bae826efecf0429f9545389, chrM 2373c72ee365f54293a5022d5d500bf7)
# as chrX_PATERNAL, chrY_PATERNAL, chrM_PATERNAL. Checks: B6 names and lengths equal the B6 half of hicpro/chrom.sizes, X/Y md5 equal the ISAAC ones.
set -euxo pipefail
date; hostname
IMG=/moosefs/guarracino/sifs/hicpro-latest.simg; E=/usr/local/anaconda/envs/HiC-Pro_v3.0.0/bin
run() { singularity exec --bind /scratch,/moosefs $IMG /bin/bash -c "export PATH=$E:\$PATH; $*"; }
M=/moosefs/guarracino/HPRCv2/data/mouse_T2T; R=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap; O=$R/index_b6xym
[ ! -e $O ] || { echo "ERROR $O exists, never overwrite"; exit 1; }
W=/scratch/guarracino/tmp/phrs/b6xymidx.${SLURM_JOB_ID}; mkdir -p $W; trap 'rm -rf $W' EXIT
sed -E 's/^>(B6#1#)?([^ \t]+).*$/>\2_PATERNAL/' $M/B6.PanSN.fa > $W/mouse_b6xym.fa
zcat $R/mhaesc/mhaESC_v1.1.XYM.fa.gz | sed -E 's/^>(chr[XYM])$/>\1_PATERNAL/' >> $W/mouse_b6xym.fa
run samtools faidx $W/mouse_b6xym.fa
grep -v -E "^chr[XYM]_PATERNAL" $W/mouse_b6xym.fa.fai | cut -f1,2 | sort > $W/b6.sizes; grep "_PATERNAL" $M/hic/hicpro/chrom.sizes | sort > $W/old.sizes
cmp $W/b6.sizes $W/old.sizes; echo "B6 part: $(wc -l < $W/b6.sizes) sequences equal to the B6 half of the combined reference"
for c in chrX chrY chrM; do m=$(run samtools faidx $W/mouse_b6xym.fa ${c}_PATERNAL | grep -v '^>' | tr -d '\n' | md5sum | cut -c1-32); echo "$c md5 $m"; done | tee $W/xy.md5
grep -q "chrX md5 67df505bd4066a1a1297f665a5fe4f16" $W/xy.md5; grep -q "chrY md5 12f254ed8bae826efecf0429f9545389" $W/xy.md5; grep -q "chrM md5 2373c72ee365f54293a5022d5d500bf7" $W/xy.md5
echo "sequences $(wc -l < $W/mouse_b6xym.fa.fai), bp $(awk '{s+=$2} END {print s}' $W/mouse_b6xym.fa.fai)"
run bowtie2-build --threads 32 $W/mouse_b6xym.fa $W/mouse_b6xym > $W/build.log 2>&1; tail -2 $W/build.log
mkdir -p $O.part; cp $W/mouse_b6xym.* $W/build.log $W/xy.md5 $O.part/; cut -f1,2 $W/mouse_b6xym.fa.fai > $O.part/chrom.sizes
(cd $O.part && md5sum mouse_b6xym.fa *.bt2 chrom.sizes > md5.txt); mv $O.part $O; cat $O/md5.txt
date; echo done
