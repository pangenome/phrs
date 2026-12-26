#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 24
#SBATCH --mem=60G
#SBATCH -t 1-00:00:00
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07,tux05
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/twin/logs/%x.%j.log
# The correlation that placement errors alone give at every mapping-quality threshold. The simulation without contacts between ends (distances, lengths and errors of the real reads, depth of the real map at every end)
# is filtered at MAPQ >= T like the real map, takes the place of the ends in the real map of the same threshold (splice_twin.py), and goes through the balance and the statistics of the real maps
# (rebalance_stats.sbatch, Hi-C with --mad-max 0). With SEED = real the ends of the real map take their own place: the statistics must be those of the real maps (control).
# usage: sbatch -J tm_NAME twin_mapq.sbatch porec|cifi|HG002|CHM13 SEED|real OUT_DIR SCRIPTS_DIR
set -euxo pipefail
A=$1; SD=$2; O=$3; T=$4; P=/moosefs/guarracino/HPRCv2/PHR_III; X=$P/simhic_final33; R=$X/realdist; E=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin; HX=/moosefs/guarracino/condatools/hicexplorer/3.7.4/bin/cooler; G=HG002; MQ="1 2 5 10 20 30"; BA=""; SM=HG002_$A
export SIMQ=$X SIMA=$X/analysis/community_based PHR_TSV=$P/flank5mb/check/out/w500final33.f773342.calls.tsv SIM_TSV=$(ls $X/inputs/*.similarity.tsv.gz) SEQ_COMMS=$P/similarity/hprcv2.1Mb.subtelo.arm-leiden.communities.tsv ARM_DIST=$P/pggb_final33/cascade/arm_dist_matrix.tsv
case $A in
  porec) CAL=$R/twin_porec_101/calib_real.mq0; RK=10; a=(--enzyme NlaIII --preset map-ont --site CATG --errors "0.005 0.0025 0.0025" --profile $X/profiles/hg002_porec_whole.tsv.gz); EX="--dist $T/dist_porec.adj2.tsv --lengths $R/profiles/w_porec1_every150.monomers.tsv.gz,$R/profiles/w_porec2_every150.monomers.tsv.gz --lengths-sim $R/porec_len_61/monomers.tsv.gz";;
  cifi) CAL=$R/twin_cifi_101/calib_real.mq0; RK=3; a=(--enzyme DpnII --preset map-hifi --site GATC --errors "0.0005 0.00025 0.00025" --profile $R/profiles/hg002_cifi_every10.tsv.gz); EX="--dist $T/dist_cifi.adj2.tsv --lengths $R/profiles/w_cifi_every15.monomers.tsv.gz --lengths-sim $R/cifi_len_61/monomers.tsv.gz,$R/cifi_len_71/monomers.tsv.gz,$R/cifi_len_81/monomers.tsv.gz";;
  HG002 | CHM13) G=$A; SM=$A; BA="--mad-max 0"; CAL=$R/twin_${G}_11/calib_real; RL=250; [ $G = HG002 ] || RL=150; EX="--dist $R/dist_$G.inner.tsv";;
  *) echo "ERROR unknown map $A"; exit 2;;
esac
g=${G,,}; DOM=$X/${g}_null.domains.tsv; FA=$X/${g}_null.ext.fa.gz; date; hostname; [ ! -e $O ]; mkdir -p $O; V=/scratch/$USER/tmp/phrs/tm.$SLURM_JOB_ID; mkdir -p $V; trap 'rm -rf $V' EXIT
real () { case $A$1 in porec* | cifi*) echo $X/mapq_sweep/$A/mq$1/$A.mcool;; HG0021 | HG0022 | CHM131 | CHM132) echo $X/mapq/$A.mapq$1.mcool;; *) echo $X/mapq_sweep/$A.mapq$1.mcool;; esac; }
sim () { if [ $SD = real ]; then real $1; elif [ $A = $G ]; then echo $V/twin/sim.mapq$1.mcool; else echo $V/twin/sim.mq$1.mcool; fi; }
if [ $SD != real ]; then
  $E/python3 - $CAL.pairs.tsv $DOM $V/depth.tsv <<'PY'
import csv, sys
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t")); S = {r["end_" + k]: float(r["scale_" + k]) for r in rd(sys.argv[1]) for k in "ab"}; L = [d["end"] for d in rd(sys.argv[2])]; bad = sorted(e for e in S if not S[e] > 0); lo = min(x for x in S.values() if x > 0)
assert set(S) <= set(L); print("ends", len(L), "without scale, given the smallest one", bad, "without pairs in the calibration (factor 1)", sorted(set(L) - set(S))); open(sys.argv[3], "w").writelines(f"{e}\t{lo if e in bad else S.get(e, 1)}\n" for e in L)
PY
  EX="--seed $SD --depth $V/depth.tsv $EX"
  if [ $A = $G ]; then
    bash $T/sim_hic_null.sbatch --sample $G --domains $DOM --fasta $FA --sim $T/sim_hic_null.py --pairs-per-kb 60 --read-len $RL --profile $X/profiles/${g}_hic_whole.tsv.gz --extra "$EX" --out $V/twin
    bash $X/hic_mapq_filter.sbatch --pairs $V/twin/sim.allValidPairs --sizes $P/HiC/$G/chrom.sizes --thresholds "$MQ" --out $V/twin/sim
  else # pore-c-py writes one line per read: the full log stays on the node
    rc=0; MAPQS="$MQ" bash $T/sim_porec_null.sbatch "${a[@]}" --domains $DOM --fasta $FA --sim $T/sim_porec_null.py --reads-per-kb $RK --extra "$EX" --out $V/twin > $V/sim.log 2>&1 || rc=$?
    grep -v "has no modified bases" $V/sim.log > $O/sim.log; [ $rc = 0 ]
  fi; date
fi
one () {
  $E/python3 $T/splice_twin.py $DOM $(sim $1) $(real $1) $V/s$1.cool; $E/cooler zoomify -n 3 $V/s$1.cool -r 20000,50000 -o $V/s$1.mcool; rm $V/s$1.cool
  for r in 50000 20000; do $HX balance $BA $V/s$1.mcool::resolutions/$r; done
  bash $X/rebalance_stats.sbatch --sample $SM --mcool $V/s$1.mcool --fai $P/HiC/$G/$G.fa.gz.fai --domains $DOM --balance-args "$BA" --out $O/mq$1; rm $V/s$1.mcool
}
ps=(); for t in $MQ; do one $t > $O/mq$t.log 2>&1 & ps+=($!); done; bad=0; for x in ${ps[@]}; do wait $x || bad=1; done; date
for t in $MQ; do for r in 50000 20000; do echo "RESULT $A seed $SD MAPQ>=$t $r $(grep -P '^mantel' $O/mq$t/stats_$r/*global_test.tsv | cut -f6,7) ends with a weight $(grep "^$r bp rebalanced" $O/mq$t/weights.log | sed 's/.* bin //') $(grep -h "^real contacts" $O/mq$t.log)"; done; done; [ $bad = 0 ]; echo done
