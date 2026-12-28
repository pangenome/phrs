#!/bin/bash
#SBATCH -J uniqrand
#SBATCH -p workers,tux
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 4:00:00
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/twin/logs/%x.%j.log
# usage: sbatch unique_bins_random.sbatch SCRIPTS_DIR OUT_TSV (new)
set -euxo pipefail
P=/moosefs/guarracino/HPRCv2/PHR_III; H=$P/HiC; Q=$P/simhic_final33/uniqbins5; [ ! -e $2 ]; date; hostname; a=()
for x in CHM13_HiC:chm13:CHM13/hicpro_output/cool/CHM13.mcool HG002_HiC:hg002:HG002/hicpro_output/cool/HG002.mcool HG002_PoreC:hg002:HG002/porec_output/porec.mcool HG002_CiFi:hg002:HG002/cifi_output/cifi.mcool; do IFS=: read n g m <<< $x; a+=("$n=$H/$m:$Q/$g.t0.05.bins.tsv:$Q/$g.t0.05.$n.regions.tsv"); done
/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3 $1/unique_bins_random.py $P/pggb_final33/cascade/arm_dist_matrix.tsv 1000 "${a[@]}" > $2.part; mv $2.part $2; cat $2; date; echo done
