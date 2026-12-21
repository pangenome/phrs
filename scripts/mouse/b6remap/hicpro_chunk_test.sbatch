#!/bin/bash
#SBATCH -J hp_chunktest
#SBATCH -p workers,tux
#SBATCH -c 48
#SBATCH --mem=120G
#SBATCH -t 6:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,tux05
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap/logs/%x.%j.log
# Known-answer test of the part scheme: the first 2,000,000 pairs of SRR12376885 mapped as one input (one part) and as two parts,
# each through hicpro_part.sbatch steps and hicpro_merge.sbatch. Pass if the deduplicated contacts (chr1 pos1 chr2 pos2 strand1 strand2,
# sorted) are identical. Runs the two schemes inside this job by calling the two scripts with bash (SLURM variables inherited).
set -euxo pipefail
R=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap; T=${1:-$R/hicpro/chunktest.$SLURM_JOB_ID}; FQ=/moosefs/guarracino/HPRCv2/data/mouse_T2T/hic/SRR12376885
if [ $# -eq 0 ]; then  # with a directory of an earlier test as argument: only merge and compare its parts
[ ! -e $T ] || { echo "ERROR $T exists"; exit 1; }; mkdir -p $T
sed "s|O=\$R/hicpro/parts/\$S/p\$P|O=$T/parts/\$S/p\$P|" $R/scripts/hicpro_part.sbatch > $T/part.sh
bash $T/part.sh one SRR12376885 1 1 2000000 ${FQ}_1.fastq.gz ${FQ}_2.fastq.gz
for P in 1 2; do bash $T/part.sh two SRR12376885 $P 2 2000000 ${FQ}_1.fastq.gz ${FQ}_2.fastq.gz; done
fi
bash $R/scripts/hicpro_merge.sbatch one 1 $T/parts/one $T/merged/one
bash $R/scripts/hicpro_merge.sbatch two 2 $T/parts/two $T/merged/two
for s in one two; do cut -f2,3,4,5,6,7 $T/merged/$s/$s.allValidPairs | LC_ALL=C sort > $T/$s.contacts; echo "$s: $(wc -l < $T/$s.contacts) contacts, md5 $(md5sum < $T/$s.contacts | cut -c1-32)"; done
cmp $T/one.contacts $T/two.contacts && echo "PASS: identical contacts"
