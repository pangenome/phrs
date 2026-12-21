#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 16
#SBATCH --mem=120G
#SBATCH -t 24:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,tux05
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap/logs/%x.%j.log
# HiC-Pro 3.0.0 merge_persample over the parts of one run (hicpro_part.sbatch): sort-merge of the part validPairs and duplicate removal,
# as HiC-Pro does over the chunks of one sample. Writes hicpro/merged/SAMPLE/SAMPLE.allValidPairs + the merge log and stats.
# usage: sbatch -J hm_SAMPLE hicpro_merge.sbatch SAMPLE K [PARTS_DIR OUT_DIR]
set -euxo pipefail
S=$1; K=$2; R=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap; PD=${3:-$R/hicpro/parts/$S}; O=${4:-$R/hicpro/merged/$S}
IMG=/moosefs/guarracino/sifs/hicpro-latest.simg; date; hostname; echo "sample $S parts $K from $PD to $O"
[ ! -e $O ] || { echo "ERROR $O exists, never overwrite"; exit 1; }
W=/scratch/guarracino/tmp/phrs/hm.$S.$SLURM_JOB_ID; mkdir -p $W/in/$S $W/output; trap 'rm -rf $W' EXIT
for P in $(seq 1 $K); do f=$(ls $PD/p$P/data/*.validPairs); [ $(echo "$f" | wc -l) -eq 1 ]; cp $f $W/in/$S/; echo "part $P: $(wc -l < $f) valid pairs"; done
cp $R/index_b6xym/chrom.sizes $W/; mkdir $W/bowtie2_index  # HiC-Pro checks that genome sizes and index exist even when it only merges
sed -E "s|^N_CPU = .*|N_CPU = $SLURM_CPUS_PER_TASK|; s|^REFERENCE_GENOME = .*|REFERENCE_GENOME = mouse_b6xym|" /moosefs/guarracino/HPRCv2/data/mouse_T2T/hic/hicpro/config-hicpro.txt > $W/config-hicpro.txt
singularity exec --bind $W:/input:ro --bind $R/index_b6xym:/input/bowtie2_index:ro --bind $W/output:/output $IMG /bin/bash -c "export PATH=/usr/local/anaconda/envs/HiC-Pro_v3.0.0/bin:/HiC-Pro_3.0.0/bin:/HiC-Pro_3.0.0/scripts:\$PATH; cd /output; HiC-Pro -i /input/in -o /output/hicpro_output -c /input/config-hicpro.txt -s merge_persample"
H=$W/output/hicpro_output; ls -la $H/hic_results/data/$S/; cat $H/logs/$S/merge_valid_interactions.log
mkdir -p $O.part; cp $H/hic_results/data/$S/$S.allValidPairs $O.part/; cp -r $H/logs/$S $O.part/logs; cp -r $H/hic_results/stats/$S $O.part/stats
mv $O.part $O; echo "allValidPairs lines $(wc -l < $O/$S.allValidPairs)"; date; echo done
