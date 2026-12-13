#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 2:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
# Post-processing of the WashU v1.3.1-patch1 scans: drawn runs (fig5_runs.sh with the repo plotter), Merqury rate tables,
# run statistics (pedigree_run_stats.py) and the per-transmission numbers quoted in the paper and the letter.
# usage: sbatch p1_post.sbatch main P1_ROOT KID_H2   (after the 3 patch1 scans, the released v1.3.1 pat scan and Merqury)
#        sbatch p1_post.sbatch permuted P1_ROOT          (after the 2 permuted-pair scans)
#   P1_ROOT: washu_v131/p1 (scripts in P1_ROOT/scripts); KID_H2: KID.m hap2 chromosomes, comma list (1,3,...,X).
# Runs with the node's /usr/bin/python3 (3.7.3 on octopus): Python >= 3.12 sums floats with compensation and moves
#   merqury_kmers_query_expected of the v1.1 run from 36.2 to 36.1 (checked 2026-12-07).
# out (new dirs only): P1_ROOT/runs/{pat,mat,kid}, runs_rel131/pat, rates/, stats/ (main); P1_ROOT/perm/CID/runs (permuted)
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
# main mode, optional args 4-7 (v1.3.2 rerun 2026-12-13): release dir, version tag (merqury/TAG, rates TAG.*), annotation dir, K15 table;
# without them the patch1 values below (the run behind the paper until 2026-12-13)
MODE=$1; P1=$2; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; SC=$P1/scripts
R=${4:-$D/release_v1.3.1-patch1}; VT=${5:-p1}; ANNOT=${6:-$D/annot_p1}
K15=${7:-/moosefs/guarracino/HPRCv2/PHR_III/similarity/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv}
log () { echo "[$(date -Is)] $*"; }
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/p1post.XXXX)
trap 'rc=$?; rm -rf $W; echo "exit status $rc at line ${LINENO}"' EXIT
log "host $(hostname) mode $MODE root $P1 python $(python3 --version 2>&1) release $R tag $VT annot $ANNOT k15 $K15 (md5 $(md5sum < $K15 | cut -c1-32))"
sed 's/parents\[4\]/parents[1]/' $SC/fig5_ribbon_plotter.py > $W/fig5_ribbon_plotter.py
[ $(grep -c 'parents\[1\]' $W/fig5_ribbon_plotter.py) -eq 1 ] || { echo "ERROR plotter ROOT line not found once"; exit 1; }
export FIG5_PLOTTER=$W/fig5_ribbon_plotter.py
runs () {  # CID INPUTS_DIR SIMILARITY_DIR OUT_DIR
  [ ! -e $4 ] || { echo "ERROR $4 exists"; exit 1; }
  bash $SC/fig5_runs.sh $3/outputs/$1.class_winners.impg_similarity.tsv.gz $1 $2 $4
  log "$1 runs by category (runs, bp): $(awk -F'\t' 'NR > 1 {n[$NF]++; b[$NF] += $10} END {for (c in n) printf "%s %d %d; ", c, n[c], b[c]}' $4/$1.whole_genome_ribbon_runs.tsv)"
}
if [ $MODE = main ] || [ $MODE = stats ]; then
  KID2=$3
  if [ $MODE = main ]; then  # stats: rates and statistics only, on the runs of an earlier main run
  runs PAN027pat_vs_PAN011_joint $P1/inputs $P1/n18/pat $P1/runs/pat
  runs PAN027mat_vs_PAN010_joint $P1/inputs $P1/n18/mat $P1/runs/mat
  runs PAN028mat_vs_PAN027_joint $P1/inputs $P1/n18/kid $P1/runs/kid
  runs PAN027pat_vs_PAN011_joint $D/inputs_v131 $P1/n18_rel131/pat $P1/runs_rel131/pat
  fi
  # genome-wide Merqury rates, as g1_changes_report.py: error k-mers (lines of the _only.bed) / haplotype length (fai, with N)
  for SM in PAN010 PAN011 PAN027 PAN028; do for h in 1 2; do [ -s $P1/merqury/$VT/$SM/${SM}_hap${h}_only.bed.gz ] || { echo "ERROR missing $P1/merqury/$VT/$SM/${SM}_hap${h}_only.bed.gz"; exit 1; }; done; done
  [ ! -e $P1/rates ] || { echo "ERROR $P1/rates exists"; exit 1; }; mkdir -p $P1/rates
  for SM in PAN010 PAN011 PAN027 PAN028; do
    { printf "version\tsample\thaplotype\tfinal_bp\tmerqury_kmers_final\n"
      for h in 1 2; do
        n=$(zcat $P1/merqury/$VT/$SM/${SM}_hap${h}_only.bed.gz | wc -l); bp=$(awk -F'\t' '{s += $2} END {printf "%.0f", s}' "$R/assemblies/$SM#$h.fa.gz.fai")
        m=$(awk -F'\t' -v s=$SM -v h=$h '$2 == s && $3 == h {print $7}' $R/manifest.tsv)
        [ "$bp" = "$m" ] || { echo "ERROR $SM#$h fai length $bp, manifest $m"; exit 1; }
        printf "$VT\t$SM\t$h\t$bp\t$n\n"; done; } > $P1/rates/$VT.$SM.summary.tsv
    log "rates $SM: $(tail -n +2 $P1/rates/$VT.$SM.summary.tsv | tr '\n' ';')"
  done
  [ ! -e $P1/stats ] || { echo "ERROR $P1/stats exists"; exit 1; }; mkdir -p $P1/stats
  PRS_ANNOT=$ANNOT PRS_MERQURY=$P1/merqury PRS_TAGS=PAN010=$VT,PAN028=$VT,PAN011=$VT,PAN027=$VT PRS_SUMMARY_GLOB="$VT.*.summary.tsv" PRS_KID2=$KID2 \
    python3 $SC/pedigree_run_stats.py $D $K15 $P1/rates $P1/stats/pedigree_runs \
    $P1/runs/pat/PAN027pat_vs_PAN011_joint.whole_genome_ribbon_runs.tsv:pat:PAN027:2:PAN011 \
    $P1/runs/mat/PAN027mat_vs_PAN010_joint.whole_genome_ribbon_runs.tsv:mat:PAN027:1:PAN010 \
    $P1/runs/kid/PAN028mat_vs_PAN027_joint.whole_genome_ribbon_runs.tsv:kid:PAN028:kid:PAN027 2> $P1/stats/pedigree_runs.log
  cat $P1/stats/pedigree_runs.log
  # numbers quoted in paper.tex and the letter that are not in summary.tsv: per transmission and category, Merqury split PAR1 / rest,
  # acrocentric runs per flank, PAR1 identities (one table, statistic <tab> value). runs.tsv has CRLF ends (csv.DictWriter).
  awk -F'\t' '{sub(/\r$/, "")} NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next}
    {t = $c["transmission"]; k = $c["category"]; n[t "\t" k]++; b[t "\t" k] += $c["bp"]
     p = (k == "PAR_XY") ? "PAR1" : "not_PAR1"; mq[p "\tquery"] += $c["kmers_query"]; me[p "\tquery"] += $c["kmers_query_expected"]
     mq[p "\tdonor"] += $c["kmers_donor"]; me[p "\tdonor"] += $c["kmers_donor_expected"]
     if (k == "acro_acro") fl[t "\t" $c["query_arm"]]++
     if (k == "PAR_XY") printf "PAR1_run\t%s %s bp %s same %s inter %s\n", $c["query"], $c["donor"], $c["bp"], $c["mean_same_identity"], $c["mean_inter_identity"]}
    END {for (x in n) printf "runs\t%s\t%d\t%d\n", x, n[x], b[x]; for (x in mq) printf "merqury\t%s\t%d\t%.1f\n", x, mq[x], me[x]; for (x in fl) printf "acro_flank\t%s\t%d\n", x, fl[x]}' \
    $P1/stats/pedigree_runs.runs.tsv | sort > $P1/stats/paper_numbers.tsv
  cat $P1/stats/paper_numbers.tsv
elif [ $MODE = permuted ]; then
  for CID in PAN027pat_vs_PAN010_joint PAN027mat_vs_PAN011_joint; do runs $CID $P1/inputs_perm $P1/perm/$CID $P1/perm/$CID/runs; done
else echo "ERROR unknown mode $MODE"; exit 2; fi
log DONE
