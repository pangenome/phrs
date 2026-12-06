#!/bin/bash
# Rerun, from scratch, of the R1-M4 Hi-C / Pore-C / CiFi placement-error simulation chain (simhic, 2026-11-26..12-04;
# commands_in_order.txt) with the current repository scripts, in a NEW directory X, for one PHR set:
#   reg: X=/moosefs/guarracino/HPRCv2/PHR_III/simhic_reg_paper  paper PHR calls, paper pggb similarity, paper arm communities
#        and arm distances (regression: with the same seeds it must reproduce simhic where the scripts did not change)
#   fin: X=/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33    final calls (w500final33), pggb_final33 similarity, arm
#        distances of pggb_final33 reordered to the paper order; arm communities: the paper file (same partition and labels
#        as pggb_final33/communities, checked below)
# Same scripts, parameters and seeds as the original jobs; every path moves into X. PHR-independent outputs are symlinked
# from simhic, not recomputed: real MAPQ >= 1/2 Hi-C matrices, real Pore-C and CiFi reruns, real-read profiles, A/B
# eigenvectors, and the logs of those jobs. The upstream PHR inputs (PHR and flank windows, contact matrices,
# phr_pair_correlation, global tests of the real matrices) come from contact_stats.sbatch on the paper's real matrices with
# the run's PHR_TSV / SIM_TSV / SEQ_COMMS / ARM_DIST. Writes only inside X. Never writes in simhic. Run on octopus01.
# The SIM_TSV arm-pair cache (analyze_hic_communities.py writes SIM_TSV.arm_pair_jaccard.tsv next to SIM_TSV): reg uses the
# paper file, whose cache exists (checked, read only); fin uses a symlink X/inputs/<similarity>, so the cache is written in
# X/inputs by the first upstream job, before any other contact_stats job starts.
# --dry-run: read-only checks, then prints every command that would write (mkdir, cp, ln, sbatch) and submits nothing.
# usage: bash run_simchain.sh reg|fin SRC_DIR [--dry-run]   (SRC_DIR holds hic/ = patched scripts/hic and new/)
set -euxo pipefail
RUN=${1:?reg or fin}; SRC=${2:?SRC_DIR}; DRY=0; [ "${3:-}" = --dry-run ] && DRY=1
unset PY EXTRA E1DIR CC_REF_DIR SC_SIM_LOGS SC_LOG_FU_CIFI SC_LOG_RERUN_CIFI SC_MAPQ_LOGS SIMQ SIMA PHR_TSV SIM_TSV SEQ_COMMS ARM_DIST
P=/moosefs/guarracino/HPRCv2/PHR_III; ORIG=$P/simhic; HC=$P/HiC; DATA=/moosefs/guarracino/HPRCv2/data
log () { echo "[$(date -Is)] $*"; }
die () { echo "ERROR $*"; exit 1; }
w () { if [ $DRY = 1 ]; then echo "DRY: $(printf '%q ' "$@")"; else "$@"; fi; }  # every command that writes
m5 () { md5sum < $1 | cut -c1-32; }
PAPER_SIM=$P/pggb/hprcv2.1Mb.telo_trimmed.p95.id95/hprcv2.1Mb.telo_trimmed.p95.id95.fa.gz.6e0e250.11fba48.645f51d.smooth.final.similarity.tsv.gz
PAPER_COMMS=$P/similarity/hprcv2.1Mb.subtelo.arm-leiden.communities.tsv
case $RUN in
  reg) X=$P/simhic_reg_paper; PHR_TSV=$P/all-vs-all.1Mb.p95.id95.len.tsv; SIM_SRC=$PAPER_SIM; SIM_TSV=$PAPER_SIM
       SEQ_COMMS=$PAPER_COMMS; ARM_DIST=$P/similarity/hprcv2.1Mb.subtelo.arm_dist_matrix.tsv
       [ -s $SIM_TSV.arm_pair_jaccard.tsv ] || die "no cache $SIM_TSV.arm_pair_jaccard.tsv: contact_stats would write it outside X";;
  fin) X=$P/simhic_final33; PHR_TSV=$P/flank5mb/check/out/w500final33.f773342.calls.tsv
       SIM_SRC=$(ls $P/pggb_final33/pggb/*.smooth.final.similarity.tsv.gz); [ $(echo "$SIM_SRC" | wc -l) -eq 1 ] || die "expected one similarity table"
       SIM_TSV=$X/inputs/$(basename $SIM_SRC); SEQ_COMMS=$PAPER_COMMS; ARM_DIST=$P/pggb_final33/cascade/arm_dist_matrix.tsv
       FIN_COMMS=$P/pggb_final33/communities/arm.arm-leiden.communities.tsv; FIN_FAI=$P/pggb_final33/hprcv2.1Mb.telo_trimmed.p95.id95.final33.fa.gz.fai
       [ -s $FIN_FAI ] || die "missing $FIN_FAI"
       nz () { awk -F'\t' 'NR > 1 {sub(/arm$/, "", $1); print $1 "\t" $2}' $1 | sort; }
       cmp <(nz $PAPER_COMMS) <(nz $FIN_COMMS) || die "arm communities of $FIN_COMMS differ from $PAPER_COMMS"
       log "arm communities: $FIN_COMMS has the same arms, partition and labels as $PAPER_COMMS ($(nz $FIN_COMMS | wc -l) arms); SEQ_COMMS = the paper file";;
  *) die "run $RUN";;
esac
log "run $RUN; X $X; dry run $DRY; SRC $SRC; PHR_TSV $PHR_TSV ($(m5 $PHR_TSV), $(( $(wc -l < $PHR_TSV) - 1 )) rows); SIM $SIM_SRC ($(stat -c %s $SIM_SRC) bytes); SIM_TSV $SIM_TSV; SEQ_COMMS $SEQ_COMMS ($(m5 $SEQ_COMMS)); ARM_DIST $ARM_DIST ($(m5 $ARM_DIST))"
if [ -e $X ]; then [ $DRY = 1 ] && log "NOTE $X exists: a real run would stop here" || die "$X exists"; fi
[ "$(readlink -f $X)" != "$(readlink -f $ORIG)" ] || die "X is simhic"
# inputs that must exist (read-only checks)
IN="$HC/HG002/HG002.fa.gz $HC/CHM13/CHM13.fa.gz $HC/HG002/HG002.fa.gz.fai $HC/CHM13/CHM13.fa.gz.fai $HC/HG002/chrom.sizes $HC/CHM13/chrom.sizes
 $HC/HG002/hicpro_output/cool/HG002.mcool $HC/CHM13/hicpro_output/cool/CHM13.mcool $HC/HG002/porec_output/porec.mcool $HC/HG002/cifi_output/cifi.mcool
 $DATA/HiC/HG002/HG002.HiC_1_NovaSeq_1_S1_L001_R1_001.fastq.gz $DATA/HiC/CHM13/CHM13.rep1_lane1_R1.fastq.gz $DATA/HiC/CHM13/CHM13.rep2_lane1_R1.fastq.gz"
for f in $IN; do [ -e $f ] || die "missing input $f"; done
# PHR-independent outputs of simhic reused through symlinks (evidence in PLAN.md section 1)
LINKS="mapq/HG002.mapq1.mcool mapq/HG002.mapq2.mcool mapq/CHM13.mapq1.mcool mapq/CHM13.mapq2.mcool
 profiles/hg002_hic_whole.tsv.gz profiles/hg002_hic_whole.real_rates.tsv profiles/hg002_hic_whole.position.tsv
 profiles/chm13_hic_whole.tsv.gz profiles/chm13_hic_whole.real_rates.tsv profiles/chm13_hic_whole.position.tsv
 profiles/hg002_porec_whole.tsv.gz profiles/hg002_porec_whole.real_rates.tsv profiles/hg002_porec_whole.position.tsv
 rerun_mapq/cifi/mq0/cifi.mcool rerun_mapq/cifi/mq1/cifi.mcool rerun_mapq/porec_v2/mq0/porec.mcool rerun_mapq/porec_v2/mq1/porec.mcool
 armcov/chm13.e1.bedgraph armcov/hg002.e1.bedgraph
 logs/mapqHG002.2882731.log logs/mapqCHM13.2882732.log logs/rerun_cifi.2887441.log.filtered logs/rerun_porec2.2890449.log
 logs/wprof_hg002.2889801.log logs/wprof_chm13.2889806.log logs/wprof_porec.2889812.log logs/armcov.2893546.log"
for f in $LINKS; do [ -e $ORIG/$f ] || die "missing $ORIG/$f"; done
CYTO=$ORIG/armcov_scripts/chm13v2.0_cytobands_allchrs.bed; [ -e $CYTO ] || die "missing $CYTO"
HIC="extract_loci_fasta.sbatch sim_hic_null.sbatch sim_hic_null.py sim_porec_null.sbatch sim_porec_null.py hic_mapq_filter.sbatch contact_stats.sbatch
 mapq_stats_runs.sh sim_stats_runs.sh sim_hic_rates.py calibrate_artefact.py calibrate_runs.sh calibrate_runs_mapq1.sh calibrate_runs_rest.sh
 chm13_rl150_followup.sh corrected_stats.sbatch subtract_artefact.py corrected_res_stats.sbatch rerun_followup.sh compare_cool.py hic_error_rate.sbatch
 porec_error_rate.sbatch rebalance_stats.sbatch make_profiles.sbatch read_profile.py hic_sim_followup.sh hic_sim_followup_hg002_rest.sh
 porec_sim_followup.sh log_filter.sbatch porec_mq0_realistic.sbatch porec_mapq_rerun.sbatch sc_collect.sbatch similarity_contact_numbers.py"
ARMCOV="armcov_partial.sbatch arm_covariates.py contact_controls_r3m3.py"
UNIQ="unique_bins.sbatch unique_bins_contacts.py contact_controls_r3m3.py subset_arm_matrix.py unique_bins_sameArms.sh"
NEW="assemble_upstream.sbatch rates_step.sbatch numbers_files.sbatch check_reg.sbatch check_reg.py numbers_map.tsv"
for f in $HIC $ARMCOV $UNIQ; do [ -s $SRC/hic/$f ] || die "missing $SRC/hic/$f"; done
for f in $NEW; do [ -s $SRC/new/$f ] || die "missing $SRC/new/$f"; done
log "scripts: $(cd $SRC && md5sum hic/* new/* | awk '{printf "%s %s; ", $2, substr($1, 1, 8)}')"

# ---- staging (inside X only)
w mkdir -p $X/logs $X/inputs $X/armcov_scripts $X/uniqbins_scripts $X/mapq $X/profiles $X/armcov $X/rerun_mapq/cifi/mq0 $X/rerun_mapq/cifi/mq1 $X/rerun_mapq/porec_v2/mq0 $X/rerun_mapq/porec_v2/mq1
for f in $HIC; do w cp $SRC/hic/$f $X/; done
w cp $SRC/hic/sim_hic_rates.py $X/sim_hic_rates.v2.py   # hic_sim_followup.sh and chm13_rl150_followup.sh call sim_hic_rates.v2.py (= repo sim_hic_rates.py)
for f in $NEW; do w cp $SRC/new/$f $X/; done
for f in $ARMCOV; do w cp $SRC/hic/$f $X/armcov_scripts/; done
for f in $UNIQ; do w cp $SRC/hic/$f $X/uniqbins_scripts/; done
w ln -s $CYTO $X/armcov_scripts/; w ln -s $CYTO $X/uniqbins_scripts/
if [ $RUN = reg ]; then  # regression references of contact_controls_r3m3.py (= scripts/hic/contact_controls_r3m3.{all,inter}.tsv)
  for m in all inter; do w ln -s $ORIG/armcov_scripts/contact_controls_r3m3.$m.tsv $X/armcov_scripts/; done
  w ln -s $ORIG/uniqbins_scripts/contact_controls_r3m3.inter.tsv $X/uniqbins_scripts/
else  # no committed reference for the final set: armcov5 logs that it has none; unique_bins compares with this run's armcov5/base.inter.tsv
  w ln -s $X/armcov5/base.inter.tsv $X/uniqbins_scripts/contact_controls_r3m3.inter.tsv
  w ln -s $SIM_SRC $SIM_TSV
  w ln -s $FIN_FAI $X/inputs/
fi
w ln -s $PHR_TSV $X/inputs/phr_calls.tsv
for f in $LINKS; do w ln -s $ORIG/$f $X/$f; done
if [ $DRY = 0 ]; then printf "key\tpath\tmd5\nPHR_TSV\t$PHR_TSV\t$(m5 $PHR_TSV)\nSIM_TSV\t$SIM_TSV -> $SIM_SRC\tnot computed ($(stat -c %s $SIM_SRC) bytes)\nSEQ_COMMS\t$SEQ_COMMS\t$(m5 $SEQ_COMMS)\nARM_DIST\t$ARM_DIST\t$(m5 $ARM_DIST)\n" > $X/inputs/run_inputs.tsv
  (cd $X && md5sum $HIC sim_hic_rates.v2.py $NEW armcov_scripts/*.py armcov_scripts/*.sbatch uniqbins_scripts/*.py uniqbins_scripts/*.s*) > $X/inputs/scripts.md5; fi

# ---- submission (original order; dependencies: the original ones where the producer is rerun, plus afterok on producers
# whose original job ran earlier by hand; PHR-independent producers are symlinks and need no dependency)
EXP="ALL,SIMQ=$X,SIMA=$X/analysis/community_based,PHR_TSV=$PHR_TSV,SIM_TSV=$SIM_TSV,SEQ_COMMS=$SEQ_COMMS,ARM_DIST=$ARM_DIST"
declare -A J; n=0
[ $DRY = 1 ] || printf "key\tjob_id\tjob_name\tlog\tdependency\n" > $X/jobs.tsv
sub () {  # sub KEY JOBNAME LOGSTEM DEPENDENCY [VAR=VALUE ...] -- SBATCH_OPTIONS SCRIPT ARGS
  local k=$1 jn=$2 lg=$3 dp=$4; shift 4; local ev=()
  while [ "$1" != -- ]; do ev+=("$1"); shift; done; shift
  local c=(sbatch --parsable -D $X --export=$EXP -J $jn -o $X/logs/$lg.%j.log); [ -n "$dp" ] && c+=(--dependency=$dp); c+=("$@")
  if [ $DRY = 1 ]; then n=$((n + 1)); J[$k]=DRY$(printf %03d $n); echo "DRY: ${ev[*]:+env $(printf '%q ' "${ev[@]}")}$(printf '%q ' "${c[@]}") # $k -> ${J[$k]}"
  else J[$k]=$(env ${ev[@]+"${ev[@]}"} "${c[@]}"); [[ ${J[$k]} =~ ^[0-9]+$ ]] || die "sbatch for $k returned '${J[$k]}'"
    printf "%s\t%s\t%s\t%s\t%s\n" $k ${J[$k]} $jn $X/logs/$lg.${J[$k]}.log "${dp:-none}" >> $X/jobs.tsv; log "submitted $k ${J[$k]} ($dp)"; fi
}
ok () { local s=afterok; for k in "$@"; do s=$s:${J[$k]:?no job $k}; done; echo $s; }
any () { local s=afterany; for k in "$@"; do s=$s:${J[$k]:?no job $k}; done; echo $s; }
XA=02,05,06; XB=02,05,06,07; XC=02,05,06,07,11; x () { echo octopus${1//,/,octopus}; }
F2=$HC/HG002/HG002.fa.gz.fai; F13=$HC/CHM13/CHM13.fa.gz.fai
# U2: the paper's contact statistics on the real matrices with this run's PHR inputs (writes the SIM_TSV cache in fin)
sub u_HG002_50000 cs_HG002_50000 upstream_HG002_50000 "" -- $X/contact_stats.sbatch --sample HG002 --matrix $HC/HG002/hicpro_output/cool/HG002.mcool --resolution 50000 --fai $F2 --out $X/upstream/HG002_50000
for r in 50000 20000; do
  [ $r = 50000 ] || sub u_HG002_$r cs_HG002_$r upstream_HG002_$r "$(ok u_HG002_50000)" -- $X/contact_stats.sbatch --sample HG002 --matrix $HC/HG002/hicpro_output/cool/HG002.mcool --resolution $r --fai $F2 --out $X/upstream/HG002_$r
  sub u_CHM13_$r cs_CHM13_$r upstream_CHM13_$r "$(ok u_HG002_50000)" -- $X/contact_stats.sbatch --sample CHM13 --matrix $HC/CHM13/hicpro_output/cool/CHM13.mcool --resolution $r --fai $F13 --out $X/upstream/CHM13_$r
  for a in porec cifi; do
    sub u_HG002_${a}_$r cs_HG002_${a}_$r upstream_HG002_${a}_$r "$(ok u_HG002_50000)" -- $X/contact_stats.sbatch --sample HG002_$a --matrix $HC/HG002/${a}_output/$a.mcool --resolution $r --fai $F2 --out $X/upstream/HG002_${a}_$r
  done
done
sub u_flank_HG002 cs_flank_HG002 upstream_flank_HG002_50000 "$(ok u_HG002_50000)" "EXTRA=--flanking-kb 100" -- $X/contact_stats.sbatch --sample HG002 --matrix $HC/HG002/hicpro_output/cool/HG002.mcool --resolution 50000 --fai $F2 --out $X/upstream/flank_HG002_50000
sub u_flank_CHM13 cs_flank_CHM13 upstream_flank_CHM13_50000 "$(ok u_HG002_50000)" "EXTRA=--flanking-kb 100" -- $X/contact_stats.sbatch --sample CHM13 --matrix $HC/CHM13/hicpro_output/cool/CHM13.mcool --resolution 50000 --fai $F13 --out $X/upstream/flank_CHM13_50000
# S1 + S9: X/analysis layout, BED copies, domains and regions of HG002 and CHM13
sub upasm upasm assemble_upstream "$(ok u_HG002_50000 u_HG002_20000 u_CHM13_50000 u_CHM13_20000 u_HG002_porec_50000 u_HG002_porec_20000 u_HG002_cifi_50000 u_HG002_cifi_20000 u_flank_HG002 u_flank_CHM13)" -- $X/assemble_upstream.sbatch $X
# S2, S3
sub simfa simfa simfa "$(ok upasm)" -- $X/extract_loci_fasta.sbatch --fasta $HC/HG002/HG002.fa.gz --regions $X/hg002_null.regions.txt --out $X/hg002_null.ext.fa.gz
sub simhic simhic simhic "$(ok simfa)" -- $X/sim_hic_null.sbatch --domains $X/hg002_null.domains.tsv --fasta $X/hg002_null.ext.fa.gz --sim $X/sim_hic_null.py --pairs-per-kb 40 --out $X/null_pk40
# S6a/b mapqHG002/mapqCHM13: symlinks. S7a/b
for r in 50000 20000; do sub nullstat$r nullstat$r nullstat$r "$(ok simhic)" -- $X/contact_stats.sbatch --sample HG002 --matrix $X/null_pk40/sim.mcool --resolution $r --fai $F2 --out $X/null_pk40/stats_$r; done
# S8
sub mapqstats mapqstats mapqstats "$(ok upasm)" -- -p workers,tux -c 4 -t 12:00:00 -x $(x $XA) $X/mapq_stats_runs.sh
# S10a; S10b (superseded chm13_null_pk40, needed: sim_stats_runs.sh, calibrate_runs.sh, calibrate_runs_mapq1.sh and S4 read it)
sub simfa13 simfa13 simfa13 "$(ok upasm)" -- $X/extract_loci_fasta.sbatch --fasta $HC/CHM13/CHM13.fa.gz --regions $X/chm13_null.regions.txt --out $X/chm13_null.ext.fa.gz
sub simhic13 simhic13 simhic13 "$(ok simfa13)" -- -p workers -c 16 --exclude=$(x $XA) $X/sim_hic_null.sbatch --sample CHM13 --domains $X/chm13_null.domains.tsv --fasta $X/chm13_null.ext.fa.gz --sim $X/sim_hic_null.py --pairs-per-kb 40 --out $X/chm13_null_pk40
# S11a/b
sub simporec simporec simporec "$(ok simfa)" -- $X/sim_porec_null.sbatch --enzyme NlaIII --preset map-ont --site CATG --domains $X/hg002_null.domains.tsv --fasta $X/hg002_null.ext.fa.gz --sim $X/sim_porec_null.py --reads-per-kb 20 --errors "0.005 0.0025 0.0025" --out $X/porec_null_rk20
sub simcifi simcifi simcifi "$(ok simfa)" -- $X/sim_porec_null.sbatch --enzyme DpnII --preset map-hifi --site GATC --domains $X/hg002_null.domains.tsv --fasta $X/hg002_null.ext.fa.gz --sim $X/sim_porec_null.py --reads-per-kb 20 --errors "0.0005 0.00025 0.00025" --out $X/cifi_null_rk20
# S12, S4
sub simstats simstats simstats "$(ok simhic13 simporec simcifi upasm)" -- -p workers,tux -c 4 -t 12:00:00 -x $(x $XA) $X/sim_stats_runs.sh
sub rates rates rates "$(ok simhic simhic13)" -- $X/rates_step.sbatch $X
# S13a/b rerunT, rerunCiFi: symlinks. S14, S15 (S16 calibR not submitted: calibrate_runs.sh completes all six calls with the current calibrate_artefact.py)
sub calib calib calib "$(ok simhic simhic13 simporec simcifi upasm)" -- -p workers,tux -c 4 -t 12:00:00 -x $(x $XC) $X/calibrate_runs.sh
sub calib1 calib1 calib1 "$(ok calib)" -- -p workers,tux -c 4 -t 12:00:00 -x $(x $XC) $X/calibrate_runs_mapq1.sh
# S17a/b
sub simhic13b simhic13b simhic13b "$(ok simfa13)" -- -p workers -c 16 -x $(x $XC) $X/sim_hic_null.sbatch --sample CHM13 --domains $X/chm13_null.domains.tsv --fasta $X/chm13_null.ext.fa.gz --sim $X/sim_hic_null.py --pairs-per-kb 40 --read-len 150 --out $X/chm13_null_rl150
sub chm13fu chm13fu chm13fu "$(ok simhic13b upasm)" -- -p workers,tux -c 4 -t 12:00:00 -x $(x $XC) $X/chm13_rl150_followup.sh
# S18
sub corrT corrT corr_selftest "$(ok simhic)" -- -p workers,tux -c 4 -t 02:00:00 -x $(x $XC) $X/corrected_stats.sbatch --sample HG002 --domains $X/hg002_null.domains.tsv --sim $X/null_pk40/sim.mcool --real $X/null_pk40/sim.mcool --fai $F2 --out $X/corrected/selftest_hg002_hic --self-test 1
# S20 (original: afterok rerunCiFi; here afterok on the CiFi null simulation it calibrates against)
sub fu_cifi fu_cifi rerun_followup_cifi "$(ok simcifi upasm)" -- -p workers,tux -c 8 -t 2-00:00:00 -x $(x $XB) $X/rerun_followup.sh cifi
# S21 (the afterany pairs of the original keep two jobs at a time)
CR=$X/corrected_res; RS="-p workers,tux -x $(x $XC) $X/corrected_res_stats.sbatch"
sub cres_control_cifi cres_control_cifi cres_control_cifi "$(ok simcifi upasm)" -- $RS --out $CR/control_cifi --sample HG002_cifi --domains $X/hg002_null.domains.tsv --fai $F2 --sim $X/cifi_null_rk20/sim.mq1.mcool --real $HC/HG002/cifi_output/cifi.mcool --factor 0
sub cres_hg002_hic cres_hg002_hic cres_hg002_hic "$(any cres_control_cifi),$(ok simhic)" -- $RS --out $CR/hg002_hic --sample HG002 --domains $X/hg002_null.domains.tsv --fai $F2 --sim $X/null_pk40/sim.mcool --real $HC/HG002/hicpro_output/cool/HG002.mcool
sub cres_hg002_hic_mapq1 cres_hg002_hic_mapq1 cres_hg002_hic_mapq1 "$(any cres_hg002_hic),$(ok calib1)" -- $RS --out $CR/hg002_hic_mapq1 --sample HG002 --domains $X/hg002_null.domains.tsv --fai $F2 --sim $X/null_pk40/sim.mapq1.mcool --real $X/mapq/HG002.mapq1.mcool
sub cres_hg002_cifi cres_hg002_cifi cres_hg002_cifi "$(ok simcifi upasm)" -- $RS --out $CR/hg002_cifi --sample HG002_cifi --domains $X/hg002_null.domains.tsv --fai $F2 --sim $X/cifi_null_rk20/sim.mq1.mcool --real $HC/HG002/cifi_output/cifi.mcool
sub cres_hg002_porec cres_hg002_porec cres_hg002_porec "$(any cres_hg002_cifi),$(ok simporec)" -- $RS --out $CR/hg002_porec --sample HG002_porec --domains $X/hg002_null.domains.tsv --fai $F2 --sim $X/porec_null_rk20/sim.mq1.mcool --real $HC/HG002/porec_output/porec.mcool
sub cres_chm13_hic cres_chm13_hic cres_chm13_hic "$(ok simhic13b upasm)" -- $RS --out $CR/chm13_hic --sample CHM13 --domains $X/chm13_null.domains.tsv --fai $F13 --sim $X/chm13_null_rl150/sim.mcool --real $HC/CHM13/hicpro_output/cool/CHM13.mcool
sub cres_chm13_hic_mapq1 cres_chm13_hic_mapq1 cres_chm13_hic_mapq1 "$(any cres_chm13_hic),$(ok chm13fu)" -- $RS --out $CR/chm13_hic_mapq1 --sample CHM13 --domains $X/chm13_null.domains.tsv --fai $F13 --sim $X/chm13_null_rl150/sim.mapq1.mcool --real $X/mapq/CHM13.mapq1.mcool
# S22
sub cres_hg002_cifi_mq0 cres_hg002_cifi_mq0 cres_hg002_cifi_mq0 "$(any fu_cifi),$(ok simcifi)" -- -p workers,tux -x $(x $XB) $X/corrected_res_stats.sbatch --out $CR/hg002_cifi_mq0 --sample HG002_cifi --domains $X/hg002_null.domains.tsv --fai $F2 --sim $X/cifi_null_rk20/sim.mq0.mcool --real $X/rerun_mapq/cifi/mq0/cifi.mcool
# S23 (hic_error_rate.v2 / porec_error_rate.v2 -> current hic_error_rate.sbatch (v5) / porec_error_rate.sbatch (v3), same arguments)
sub errHG002b errHG002b err2_hg002 "$(ok simfa)" -- -p workers,tux -c 16 -x $(x $XB) $X/hic_error_rate.sbatch --sample HG002 --fastq $DATA/HiC/HG002/HG002.HiC_1_NovaSeq_1_S1_L001_R1_001.fastq.gz --read-len 250 --n 200000 --err 0.002 --out $X/errrate2_hg002
sub errCHM13b errCHM13b err2_chm13 "$(ok simfa13)" -- -p workers,tux -c 16 -x $(x $XB) $X/hic_error_rate.sbatch --sample CHM13 --fastq $DATA/HiC/CHM13/CHM13.rep1_lane1_R1.fastq.gz --read-len 150 --n 200000 --err 0.002 --out $X/errrate2_chm13
sub errPoreC errPoreC err_porec "$(ok simfa)" -- -p workers,tux -x $(x $XB) $X/porec_error_rate.sbatch --assay porec --n 5000 --reads-per-kb 0.2 --out $X/errrate2_porec
sub errCiFi errCiFi err_cifi "$(ok simfa)" -- -p workers,tux -x $(x $XB) $X/porec_error_rate.sbatch --assay cifi --n 2000 --reads-per-kb 0.2 --out $X/errrate2_cifi
# S24
for g in HG002 CHM13; do s=${g,,}; F=$HC/$g/$g.fa.gz.fai; prev=""
  for v in default madmax0 nofilter; do
    case $v in default) BA="";; madmax0) BA="--mad-max 0";; nofilter) BA="--mad-max 0 --min-nnz 0";; esac
    dep=$(ok upasm); [ -n "$prev" ] && dep="$(any $prev),$dep"
    sub rb_${s}_$v rb_${s}_$v rebal_${s}_$v "$dep" -- -p workers,tux -x $(x $XB) $X/rebalance_stats.sbatch --sample $g --mcool $X/mapq/$g.mapq2.mcool --fai $F --domains $X/${s}_null.domains.tsv --balance-args "$BA" --out $X/rebalance/${s}_mapq2_$v
    prev=rb_${s}_$v
  done
done
# S27 (hic_error_rate.v4 -> current hic_error_rate.sbatch, same arguments)
for rp in rep1 rep2; do for sk in 0 100000; do
  sub e5_${rp}_$sk e5_${rp}_$sk err5_${rp}_$sk "$(ok simfa13)" -- -p workers,tux -c 16 -x $(x $XB) $X/hic_error_rate.sbatch --sample CHM13 --fastq $DATA/HiC/CHM13/CHM13.${rp}_lane1_R1.fastq.gz --read-len 150 --n 100000 --skip $sk --err 0.002 --out $X/errrate5_chm13_${rp}_skip$sk
done; done
# S28 (wprof_hg002: symlinked profile; S28f wfu_hg002r not submitted: hic_sim_followup.sh completes with the current calibrate_artefact.py,
# and the rest script would stop on the corrected_res directories it already made)
for g in HG002:250:simfa CHM13:150:simfa13; do G=${g%%:*}; t=${g#*:}; RL=${t%%:*}; FA=${t#*:}; s=${G,,}
  sub werr1_$s werr1_$s werr_${s}_m1 "$(ok $FA)" -- -p workers,tux -c 16 -x $(x $XB) $X/hic_error_rate.sbatch --sample $G --fastq none --read-len $RL --n 200000 --err 0.002 --mate 1 --profile $X/profiles/${s}_hic_whole.tsv.gz --out $X/errrate6_${s}_m1
  sub werr2_$s werr2_$s werr_${s}_m2 "$(ok werr1_$s)" -- -p workers,tux -c 16 -x $(x $XB) $X/hic_error_rate.sbatch --sample $G --fastq none --read-len $RL --n 200000 --err 0.002 --mate 2 --profile $X/profiles/${s}_hic_whole.tsv.gz --out $X/errrate6_${s}_m2
  D=$X/null_wprof_pk40; [ $s = chm13 ] && D=$X/chm13_null_wprof_pk40
  sub wsim_$s wsim_$s wsim_$s "$(ok werr2_$s)" -- -p workers -c 16 -x $(x $XB) $X/sim_hic_null.sbatch --sample $G --domains $X/${s}_null.domains.tsv --fasta $X/${s}_null.ext.fa.gz --sim $X/sim_hic_null.py --pairs-per-kb 40 --profile $X/profiles/${s}_hic_whole.tsv.gz --out $D
  sub wfu_$s wfu_$s wfu_$s "$(ok wsim_$s upasm)" -- -p workers,tux -c 8 -t 1-00:00:00 -x $(x $XB) $X/hic_sim_followup.sh $G $D wprof
done
# S30 (wprof_porec: symlinked profile)
sub werr_porec werr_porec werr_porec "$(ok simfa)" -- -p workers,tux -c 16 -x $(x $XB) $X/porec_error_rate.sbatch --assay porec --n 0 --reads-per-kb 0.2 --profile $X/profiles/hg002_porec_whole.tsv.gz --out $X/errrate6_porec
sub wsim_porec wsim_porec wsim_porec "$(ok werr_porec)" -- -p workers,tux -c 24 -x $(x $XB) $X/sim_porec_null.sbatch --enzyme NlaIII --preset map-ont --site CATG --domains $X/hg002_null.domains.tsv --fasta $X/hg002_null.ext.fa.gz --sim $X/sim_porec_null.py --reads-per-kb 20 --errors "0.005 0.0025 0.0025" --profile $X/profiles/hg002_porec_whole.tsv.gz --out $X/porec_null_wprof
sub wfu_porec wfu_porec wfu_porec "$(ok wsim_porec upasm)" -- -p workers,tux -c 8 -t 1-00:00:00 -x $(x $XB) $X/porec_sim_followup.sh $X/porec_null_wprof wprof
# S31 logf_cifi: symlinked filtered log. S32a/b rerunPCtest, rerunPoreC2: symlinks. S32c/d (S32c original: afterok rerunPoreC2)
sub fu_porec2 fu_porec2 rerun_followup_porec2 "$(ok simporec upasm)" -- -p workers,tux -c 8 -t 2-00:00:00 -x $(x $XB) $X/rerun_followup.sh porec $X/rerun_mapq/porec_v2 _v2
sub cres_porec_mq0 cres_porec_mq0 cres_hg002_porec_mq0 "$(ok fu_porec2)" -- -p workers,tux -x $(x $XB) $X/corrected_res_stats.sbatch --out $CR/hg002_porec_mq0 --sample HG002_porec --domains $X/hg002_null.domains.tsv --fai $F2 --sim $X/porec_null_rk20/sim.mq0.mcool --real $X/rerun_mapq/porec_v2/mq0/porec.mcool
# S33: sc_collect with this run's log names
SL="simhic.${J[simhic]} simhic13b.${J[simhic13b]} simporec.${J[simporec]} simcifi.${J[simcifi]} wsim_hg002.${J[wsim_hg002]} wsim_chm13.${J[wsim_chm13]} wsim_porec.${J[wsim_porec]}"
sub sc_collect sc_collect sc_collect "$(ok mapqstats nullstat50000 nullstat20000 simstats chm13fu wfu_hg002 wfu_chm13 wfu_porec fu_cifi errHG002b errCHM13b errPoreC errCiFi e5_rep1_0 e5_rep1_100000 e5_rep2_0 e5_rep2_100000 werr1_hg002 werr2_hg002 werr1_chm13 werr2_chm13 werr_porec)" \
  "SC_SIM_LOGS=$SL" "SC_LOG_FU_CIFI=$X/logs/rerun_followup_cifi.${J[fu_cifi]}.log" -- -p workers,tux -x $(x $XB) $X/sc_collect.sbatch $X/sc_sources
# S34
sub porec_mq0_wprof porec_mq0_wprof porec_mq0_wprof "$(any cres_porec_mq0),$(ok wsim_porec)" -- $X/porec_mq0_realistic.sbatch
# S35a armcov: symlinked eigenvectors (E1DIR). S35c
sub armcov5 armcov5 armcov5 "$(ok upasm)" "E1DIR=$X/armcov" -- $X/armcov_scripts/armcov_partial.sbatch $X/armcov_scripts $X/armcov5
# S36c/d (unique_bins_sameArms.sh: launch not logged originally; here a batch job after unique_bins)
sub uniqbins uniqbins uniqbins "$(ok wsim_hg002 wsim_chm13 upasm armcov5)" -- $X/uniqbins_scripts/unique_bins.sbatch $X/uniqbins_scripts $X/uniqbins5
sub uniqsame uniqsame uniqbins_sameArms "$(ok uniqbins)" -- -p workers,tux -c 4 -t 12:00:00 -x $(x $XB) $X/uniqbins_scripts/unique_bins_sameArms.sh $X/uniqbins_scripts $X/uniqbins5
# S37 inputs: the files that similarity_contact_numbers.py reads, under their repository names
sub numfiles numfiles numbers_files "$(ok sc_collect corrT calib calib1 chm13fu cres_control_cifi cres_hg002_hic cres_hg002_hic_mapq1 cres_hg002_cifi cres_hg002_porec cres_chm13_hic cres_chm13_hic_mapq1 cres_hg002_cifi_mq0 cres_porec_mq0 rb_hg002_default rb_hg002_madmax0 rb_hg002_nofilter rb_chm13_default rb_chm13_madmax0 rb_chm13_nofilter rates wfu_hg002 wfu_chm13 wfu_porec porec_mq0_wprof fu_cifi fu_porec2)" \
  "NUM_FU_PORECV2_LOG=$X/logs/rerun_followup_porec2.${J[fu_porec2]}.log" -- $X/numbers_files.sbatch $X
ALL=$(printf '%s\n' "${!J[@]}" | sort | tr '\n' ' ')
[ $RUN = reg ] && sub check check_reg check_reg "$(any $ALL)" -- $X/check_reg.sbatch $ORIG $X
log "done: ${#J[@]} jobs $([ $DRY = 1 ] && echo '(dry run: nothing submitted, nothing written)' || echo "submitted, list in $X/jobs.tsv")"
