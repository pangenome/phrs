#!/bin/bash
# Driver: every WashU-pedigree analysis of the paper on release v1.3.1-patch1, plus the released v1.3.1 father-to-daughter
# scan for ED7B, with the scripts, parameters and batches of the final corrected-v1.1 run (PLAN.md next to this file).
# usage: bash run_p1.sh [--submit] PHASE
#   PHASE prep     : new root washu_v131/p1 (refuses an existing one), copies the repo scripts (p1_paths.patch applied) and
#                    p1_post.sbatch to p1/scripts, writes p1/g1_finals_p1.tsv, checks md5 of every copied script
#         kidphase : KID.m copy per chromosome on patch1 (kid_phase.sbatch)
#         kidcheck : KID.m hap2 list from that table, compared with KID_H2 below (stops on a difference)
#         main     : inputs (patch1 and released v1.3.1), Merqury x4, alignments, N=18 similarity, end reach, runs and
#                    statistics, Fig. 5d competition, permuted pairs (afterok dependencies between them)
#         figures  : local: class winners + fai into data/fig5_p1_* and data/fig5_rel131_*, ED4 windows + FastGA + dot plot,
#                    ED7B/ED7C panels and Source Data into REVIEW (not into submission/fig)
# Without --submit (default) nothing runs: every ssh/scp/sbatch/local command is printed, job ids are DRY_<name>.
set -euxo pipefail
SUBMIT=0; [ "${1:-}" = --submit ] && { SUBMIT=1; shift; }
PHASE=${1:?PHASE: prep, kidphase, kidcheck, main or figures}
REPO=/home/guarracino/git/phrs; HERE=$(cd "$(dirname "$0")" && pwd)
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; P1=$D/p1; R=$D/release_v1.3.1-patch1; RA=release_v1.3.1-patch1/assemblies
REL=norm_v131                       # released v1.3.1, normalized names (the pipeline's released input, inputs_v131 was built from it)
EXC=--exclude=octopus05,octopus06,octopus07,octopus11   # 07: /scratch noexec; 05, 06, 11: earlier failures
KID_H2=chr1,chr3,chr4,chr5,chr7,chr9,chr12,chr14,chr15,chr18,chr21,chr22,chrX   # v1.0 list; kidcheck must confirm it on patch1
MAT_BATCHES=4                       # 4 = the v1.1 mat run (2880969); Methods says eight groups (To decide)
TRACT="136175731 136195731"         # v1.1 tract 136,168,000-136,188,000 + 7,731 (PAN027#2#chr9 136,216,880 in v1.3.1 and patch1)
REVIEW=$HERE/review                 # local outputs of the figures phase
SCR="fig5_inputs_final.sbatch fig5_align_chunk.sbatch fig5_similarity_s.sbatch fig5_runs.sh fig5d_competition.sbatch perm_pair_scan.sbatch pedigree_run_stats.py kid_phase.sbatch merqury_run.sbatch sweepga_end_reach.sbatch sweepga_end_reach.py ed4_windows.sh"
log () { echo "[$(date '+%F %T %Z')] $*" >&2; }
run () {  # a command that writes on the cluster or locally: printed, executed only with --submit
  echo "$*"; [ $SUBMIT -eq 1 ] && eval "$@"; return 0; }
declare -A JOB
sub () {  # NAME AFTEROK_NAMES(comma, or -) SBATCH_OPTIONS_AND_SCRIPT_ARGS... ("''" = an empty argument on the cluster side)
  local n=$1 dn=$2 d= id; shift 2
  if [ "$dn" != - ]; then d="-d afterok"; for x in ${dn//,/ }; do [ -n "${JOB[$x]:-}" ] || { echo "ERROR no job $x before $n" >&2; exit 1; }; d="$d:${JOB[$x]}"; done; fi
  local c="ssh octopus01 sbatch --parsable -D $D $d -J p1_$n -o $P1/logs/$n.%j.log $*"
  if [ $SUBMIT -eq 1 ]; then id=$(eval "$c"); [[ $id =~ ^[0-9]+$ ]] || { echo "ERROR sbatch for $n returned '$id'" >&2; exit 1; }
    printf "%s\t%s\t%s\t%s\n" "$(date -Is)" "$n" "$id" "$c" >> $HERE/submitted.tsv; else id=DRY_$n; fi
  JOB[$n]=$id; echo "$c    # -> $id"; }
log "phase $PHASE submit=$SUBMIT root $P1 released $REL KID_H2 $KID_H2 MAT_BATCHES $MAT_BATCHES tract $TRACT"
case $PHASE in
prep)
  git -C $REPO apply --check --reverse $HERE/p1_paths.patch || { echo "ERROR apply $HERE/p1_paths.patch to $REPO first (git apply)" >&2; [ $SUBMIT -eq 1 ] && exit 1; }
  ssh octopus01 test ! -e $P1 || { echo "ERROR $P1 exists" >&2; exit 1; }
  run ssh octopus01 mkdir -p $P1/scripts $P1/logs
  for s in $SCR; do run scp -q $REPO/scripts/pedigree/fig5_v131_check/$s octopus01:$P1/scripts/$s; done
  run scp -q $REPO/submission/scripts/figures/fig5_ribbon_plotter.py $HERE/p1_post.sbatch octopus01:$P1/scripts/
  printf "version\tsample\tdir\n" > $HERE/g1_finals_p1.tsv
  for s in PAN010 PAN011 PAN027 PAN028; do printf "p1\t$s\t$RA\n" >> $HERE/g1_finals_p1.tsv; done
  run scp -q $HERE/g1_finals_p1.tsv octopus01:$P1/g1_finals_p1.tsv
  ( cd $REPO/scripts/pedigree/fig5_v131_check && md5sum $SCR; cd $REPO/submission/scripts/figures && md5sum fig5_ribbon_plotter.py; cd $HERE && md5sum p1_post.sbatch g1_finals_p1.tsv ) | sort -k2 > $HERE/prep.local.md5
  run "ssh octopus01 'cd $P1/scripts && md5sum $SCR fig5_ribbon_plotter.py p1_post.sbatch && cd .. && md5sum g1_finals_p1.tsv' | sort -k2 | diff - $HERE/prep.local.md5"
  ;;
kidphase)
  sub kidphase - -p workers,tux $EXC $P1/scripts/kid_phase.sbatch $D p1 $P1/check/kid_phase $RA
  ;;
kidcheck)  # KID.m = the PAN028 haplotype with the higher identity to SELF on each chromosome (reproduces the v1.0 list on v1.3.1)
  T=$(ssh octopus01 cat $P1/check/kid_phase/kid_phase.p1.tsv) || { echo "ERROR no kid_phase.p1.tsv yet" >&2; [ $SUBMIT -eq 1 ] && exit 1; T=; }
  [ -n "$T" ] || exit 0
  L=$(awk -F'\t' 'NR > 1 {split($1, k, "#"); c = k[3]; if ($4 > b[c "#" k[2]]) b[c "#" k[2]] = $4; ch[c] = 1}
      END {for (c in ch) if (b[c "#2"] > b[c "#1"]) print c}' <<< "$T" | sort -V | paste -sd,)
  log "KID.m hap2 on patch1: $L"; [ "$L" = "$KID_H2" ] || { echo "ERROR KID.m list differs from KID_H2 ($KID_H2)" >&2; exit 1; }
  ;;
main)
  sub in_p1 - -p workers,tux -c 4 --mem=8G $EXC $P1/scripts/fig5_inputs_final.sbatch --washu $D --mom $RA --dad $RA --self $RA --kid $RA --ref-inputs inputs_v131 --ref-kid fig5_kidm2/inputs_v131 --out $P1/inputs --kid-h2 $KID_H2
  # released v1.3.1 pat input: D/inputs_v131 (build_inputs.sh on norm_v131, the same names and order that fig5_inputs_final.sbatch
  # writes; rebuilding it would copy 9 GB on moosefs for the same sequence)
  for SM in PAN010 PAN011 PAN027 PAN028; do sub mq_$SM - -p workers,tux $EXC $P1/scripts/merqury_run.sbatch $D $SM $RA p1 $P1/merqury; done
  al () {  # TAG CID INPUTS K INPUT_JOB GROUPS... : one job per group set (16 cores, 128 GB as 2887429-32), then the join job
    local t=$1 cid=$2 in=$3 k=$4 ij=$5 g j=; shift 5
    for g in "$@"; do sub al_${t}_g${g//,/_} $ij -c 16 --mem=128G $EXC $P1/scripts/fig5_align_chunk.sbatch --cid $cid --in $in --out $P1/out_$t --freq 32 --piece 2000000 --batches $k --groups $g; j=$j${j:+,}al_${t}_g${g//,/_}; done
    sub al_${t}_join $j -c 16 --mem=128G $EXC $P1/scripts/fig5_align_chunk.sbatch --cid $cid --in $in --out $P1/out_$t --freq 32 --piece 2000000 --batches $k; }
  al pat PAN027pat_vs_PAN011_joint $P1/inputs 8 in_p1 0,4 1,5 2,6 3,7
  al kid PAN028mat_vs_PAN027_joint $P1/inputs 8 in_p1 0,4 1,5 2,6 3,7
  if [ $MAT_BATCHES -eq 4 ]; then al mat PAN027mat_vs_PAN010_joint $P1/inputs 4 in_p1 0 1 2 3; else al mat PAN027mat_vs_PAN010_joint $P1/inputs 8 in_p1 0,4 1,5 2,6 3,7; fi
  al rel131pat PAN027pat_vs_PAN011_joint $D/inputs_v131 8 - 0,4 1,5 2,6 3,7
  # Methods: run1 (FastGA + ALNtoPAF -T1) against the saved sweepga part of KID group 1 (2881177 on v1.1: 180,083 of 180,083 lines)
  sub chk_kid_g1 al_kid_g1_5 -c 32 --mem=200G $EXC $P1/scripts/fig5_align_chunk.sbatch --cid PAN028mat_vs_PAN027_joint --in $P1/inputs --out $P1/out_kid --freq 32 --piece 2000000 --batches 8 --check-group 1
  EMPTY="\"''\""  # the empty SWEEPGA_OVERLAP_MODE argument of 2880970/2881179/2887434, kept empty through eval and ssh
  sim () {  # TAG CID INPUTS K OUT
    sub sim_$1 al_$1_join -p tux,highmem $EXC $P1/scripts/fig5_similarity_s.sbatch $2 $3 $P1/out_$1/raw_paf/$2.frequency32.piece2000000.batches$4.paf.gz $5 ani /home/erikg/.cargo/bin/sweepga $EMPTY 18; }
  sim pat PAN027pat_vs_PAN011_joint $P1/inputs 8 $P1/n18/pat
  sim mat PAN027mat_vs_PAN010_joint $P1/inputs $MAT_BATCHES $P1/n18/mat
  sim kid PAN028mat_vs_PAN027_joint $P1/inputs 8 $P1/n18/kid
  sim rel131pat PAN027pat_vs_PAN011_joint $D/inputs_v131 8 $P1/n18_rel131/pat
  for t in pat mat kid; do
    c=$( case $t in pat) echo PAN027pat_vs_PAN011_joint;; mat) echo PAN027mat_vs_PAN010_joint;; kid) echo PAN028mat_vs_PAN027_joint;; esac )
    sub reach_$t sim_$t $EXC $P1/scripts/sweepga_end_reach.sbatch --washu $D --pafs fin.$t=$P1/n18/$t/filtered_paf/$c.18to18.paf.gz --out $P1/$t.n18.filtered_end_reach.tsv; done
  sub post sim_pat,sim_mat,sim_kid,sim_rel131pat,mq_PAN010,mq_PAN011,mq_PAN027,mq_PAN028 $P1/scripts/p1_post.sbatch main $P1 ${KID_H2//chr/}
  sub fig5d - -p workers,tux -c 16 --mem=64G $EXC $P1/scripts/fig5d_competition.sbatch $P1/fig5d_competition $P1/g1_finals_p1.tsv p1 $REL $TRACT
  sub perm_pmom in_p1 $EXC $P1/scripts/perm_pair_scan.sbatch PAN027pat_vs_PAN010_joint PAN027pat_vs_PAN011_joint PAN027mat_vs_PAN010_joint $P1 inputs $P1/scripts
  sub perm_mdad in_p1 $EXC $P1/scripts/perm_pair_scan.sbatch PAN027mat_vs_PAN011_joint PAN027mat_vs_PAN010_joint PAN027pat_vs_PAN011_joint $P1 inputs $P1/scripts
  sub perm_post perm_pmom,perm_mdad $P1/scripts/p1_post.sbatch permuted $P1  # mode not 'perm': ssh commands containing 'rm ' are denied
  ;;
figures)
  run mkdir -p $REVIEW/ed4 $REVIEW/fig
  for x in "p1 $P1/n18/pat $P1/inputs" "rel131 $P1/n18_rel131/pat $D/inputs_v131"; do set -- $x
    run scp -q octopus01:$2/outputs/PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz $REPO/data/fig5_$1_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz
    for t in query target; do run scp -q octopus01:$3/PAN027pat_vs_PAN011_joint.$t.fa.fai $REPO/data/fig5_$1_PAN027pat_vs_PAN011_joint.$t.fa.fai; done; done
  run scp -q octopus01:$P1/runs/pat/PAN027pat_vs_PAN011_joint.whole_genome_ribbon_runs.tsv $REVIEW/
  run "ssh octopus01 bash -s -- p1 $REL $P1/g1_finals_p1.tsv < $REPO/scripts/pedigree/fig5_v131_check/ed4_windows.sh > $REVIEW/ed4/ed4_p1_pairwise_windows.fa"
  run "cd $REVIEW/ed4 && FastGA -T8 -f8192 -s200 -c70 -i0.6 -pafx -P$REVIEW/ed4 ed4_p1_pairwise_windows.fa ed4_p1_pairwise_windows.fa > ed4_p1_pairwise.paf"
  run python3 -I $REPO/scripts/pedigree/fig5_v131_check/ed4_pairwise_dotplot.py $REVIEW/ed4/ed4_p1_pairwise_windows.fa $REVIEW/ed4/ed4_p1_pairwise.paf 21149 41149 $REVIEW/ed4/ED_Fig4_pairwise_alignments_p1
  run "cd $REPO && FIG5_PANELS_OUT=$REVIEW/fig ED7C_PREFIX=fig5_p1_ bash submission/scripts/figures/make_fig5_panels.sh"
  run "cd $REPO && FIG5_ZOOM_OUTDIR=$REVIEW/fig FIG5_ZOOM_REL=$REPO/data/fig5_rel131_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz FIG5_ZOOM_CORR=$REPO/data/fig5_p1_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz FIG5_ZOOM_SHIFT=7731 Rscript submission/scripts/figures/make_fig5_zoom.R"
  run "cd $REPO && PSD_OUT=$REVIEW/source_data PSD_ED4_PAF=$REVIEW/ed4/ed4_p1_pairwise.paf PSD_REL=data/fig5_rel131_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz PSD_CORR=data/fig5_p1_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz PSD_RUNS=$REVIEW/PAN027pat_vs_PAN011_joint.whole_genome_ribbon_runs.tsv PSD_SHIFT=7731 python3 -I submission/scripts/make_pedigree_source_data.py"
  ;;
*) echo "ERROR unknown phase $PHASE" >&2; exit 2;;
esac
log "phase $PHASE done"
