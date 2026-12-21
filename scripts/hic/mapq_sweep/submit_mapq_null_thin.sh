#!/bin/bash
# Why does the Hi-C Mantel rho fall at high mapping quality (submit_hic_mapq_sweep.sh)? Two controls, same scripts and inputs as the sweep.
#   null: the contact-free simulation (null_wprof_pk40, chm13_null_wprof_pk40; every similarity-contact correlation is misplacement) at MAPQ >= 1 2 5 10 20 30
#   thin: the real MAPQ >= 1 matrix thinned at random to the PHR-PHR contact number left at MAPQ >= 2 5 10 20 30 (3 seeds): the drop from fewer contacts alone
#   sparse: Pore-C thinned at random to the depth of CiFi (all contacts, and PHR-PHR contacts; 5 seeds) + one unthinned control that must give the published rho
# usage: submit_mapq_null_thin.sh test, then: submit_mapq_null_thin.sh run JOB:JOB (starts after these test jobs succeed)     (test: one thinned Hi-C matrix and the unthinned Pore-C control). Writes in X/mapq_null_thin
set -euxo pipefail
M=$1; P=/moosefs/guarracino/HPRCv2/PHR_III; X=$P/simhic_final33; HC=$P/HiC; O=$X/mapq_null_thin; L=$O/logs; mkdir -p $L; J=$O/jobs.tsv
SIM_SRC=$(ls $P/pggb_final33/pggb/*.smooth.final.similarity.tsv.gz); [ $(echo "$SIM_SRC" | wc -l) -eq 1 ]
EXP="ALL,SIMQ=$X,SIMA=$X/analysis/community_based,PHR_TSV=$P/flank5mb/check/out/w500final33.f773342.calls.tsv,SIM_TSV=$X/inputs/$(basename $SIM_SRC),SEQ_COMMS=$P/similarity/hprcv2.1Mb.subtelo.arm-leiden.communities.tsv,ARM_DIST=$P/pggb_final33/cascade/arm_dist_matrix.tsv"
SB="sbatch --parsable -p workers,tux -x octopus02,octopus05,octopus06,octopus07"
thin () { n=$1; shift; [ ! -e $O/$n ] || return 0; j=$($SB --export=$EXP -J mnt_$n -o $L/$n.%j.log $X/mapq_sweep_scripts/thin_stats.sbatch "$@" $O/$n); echo -e "$n\t$j" | tee -a $J; }
F2=$HC/HG002/HG002.fa.gz.fai; PC=$HC/HG002/porec_output/porec.mcool; CF=$HC/HG002/cifi_output/cifi.mcool; B2="$X/hg002_phr.bed $X/hg002_null.domains.tsv $F2"
tgt () { [ $2 = 2 ] && echo $X/mapq/$1.mapq2.mcool || echo $X/mapq_sweep/$1.mapq$2.mcool; }
if [ $M = test ]; then
  thin porec_unthinned HG002_porec $PC $CF $B2 none 1 ""
  thin hg002_thin20_s1 HG002 $X/mapq/HG002.mapq1.mcool $(tgt HG002 20) $B2 phr 1 "--mad-max 0"; exit 0
fi
SB="$SB --dependency=afterok:$2"
for g in HG002 CHM13; do s=${g,,}; d=null_wprof_pk40; [ $g = CHM13 ] && d=chm13_$d
  f=$($SB -J mnt_f_$s -o $L/filter_$s.%j.log $X/hic_mapq_filter.sbatch --pairs $X/$d/sim.allValidPairs --sizes $HC/$g/chrom.sizes --thresholds "1 2 5 10 20 30" --out $O/null_$g); echo -e "null_filter_$s\t$f" | tee -a $J
  for t in 1 2 5 10 20 30; do
    j=$($SB --dependency=afterok:$f --export=$EXP -J mnt_null_${s}_$t -o $L/null_${s}_$t.%j.log $X/rebalance_stats.sbatch --sample $g --mcool $O/null_$g.mapq$t.mcool --fai $HC/$g/$g.fa.gz.fai --domains $X/${s}_null.domains.tsv --balance-args "--mad-max 0" --out $O/null_${s}_mapq$t); echo -e "null_${s}_mapq$t\t$j" | tee -a $J; done
  for t in 2 5 10 20 30; do for sd in 1 2 3; do
    thin ${s}_thin${t}_s$sd $g $X/mapq/$g.mapq1.mcool $(tgt $g $t) $X/${s}_phr.bed $X/${s}_null.domains.tsv $HC/$g/$g.fa.gz.fai phr $sd "--mad-max 0"; done; done
done
for m in total phr; do for sd in 1 2 3 4 5; do thin porec_as_cifi_${m}_s$sd HG002_porec $PC $CF $B2 $m $sd ""; done; done
