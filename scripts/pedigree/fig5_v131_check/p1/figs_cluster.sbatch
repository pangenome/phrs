#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 2:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
# The figures phase of run_p1.sh on the cluster (user 2026-12-13: the laptop is off): ED6B zoom (make_fig5_zoom.R), ED6C ribbon
# (make_fig5_panels.sh) and Source_Data_ED6 (make_pedigree_source_data.py), from a copy of those repo files (REPO_TAR, git archive)
# and the scan outputs of P1_ROOT. Tools from /gnu/store (guix daemon down): R 4.5.3 + ggplot2 4.0.2 + data.table, Inkscape 1.2.1,
# Python 3.11 + openpyxl 3.1.5 (the laptop has R 4.4.3, ggplot2 4.0.3, Inkscape 1.2.2: compare the look before installing).
# Writes P1_ROOT/review/{fig,source_data,data} (new), never submission/.
# usage: sbatch figs_cluster.sbatch P1_ROOT REPO_TAR TAG CORR_SHIFT [OUT_DIR] (TAG: data prefix fig5_TAG_; CORR_SHIFT: corrected -> v1.3.1 chr9;
#   OUT_DIR new, default P1_ROOT/review)
set -euxo pipefail
P1=$1; TAR=$2; TAG=$3; CSH=$4; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; O=${5:-$P1/review}; C=PAN027pat_vs_PAN011_joint
[ ! -e $O ] || { echo "ERROR $O exists"; exit 1; }
log () { echo "[$(date -Is)] $*"; }
RP=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile; PP=/gnu/store/03zcw3lppm76lq5fwasva1fijyw91bky-profile
export R_LIBS_SITE=$RP/site-library PYTHONPATH=$(ls -d $PP/lib/python3*/site-packages) LC_ALL=C
export PATH=/gnu/store/ii55hyxih74zpx7h730a7x0dkyikmw5f-inkscape-1.2.1/bin:$RP/bin:$PP/bin:$PATH
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/figs.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc at line ${LINENO}"' EXIT
log "host $(hostname) root $P1 tar $TAR tag $TAG corr shift $CSH; $(Rscript --version 2>&1 | head -1); $(inkscape --version 2>&1 | tail -1); python $(python3 --version)"
# fonts: the plotter asks for Arial (the laptop renders msttcorefonts Arial.ttf and Arial_Bold.ttf, copied next to REPO_TAR in fonts/);
# with the cluster fallback font the row label "SELF.p (PAN027" is cut (test 2994222)
FONTS=$(dirname $TAR)/fonts; [ -s $FONTS/Arial.ttf ] && [ -s $FONTS/Arial_Bold.ttf ] || { echo "ERROR no Arial in $FONTS"; exit 1; }
printf '<?xml version="1.0"?><fontconfig><dir>%s</dir><cachedir>%s/fc</cachedir></fontconfig>\n' $FONTS $W > $W/fonts.conf; export FONTCONFIG_FILE=$W/fonts.conf
log "fontconfig $(cat $W/fonts.conf)"
mkdir $W/repo; tar -xf $TAR -C $W/repo; cd $W/repo; git init -q .; mkdir -p data
for x in "$TAG $P1/n18/pat $P1/inputs" "rel131 $P1/n18_rel131/pat $D/inputs_v131"; do set -- $x
  cp $2/outputs/$C.class_winners.impg_similarity.tsv.gz data/fig5_$1_$C.class_winners.impg_similarity.tsv.gz
  for t in query target; do cp $3/$C.$t.fa.fai data/fig5_$1_$C.$t.fa.fai; done; done
cp $P1/runs/pat/$C.whole_genome_ribbon_runs.tsv data/
md5sum data/* | tee $W/inputs.md5
mkdir -p $W/out/fig $W/out/source_data
FIG5_PANELS_OUT=$W/out/fig ED7C_PREFIX=fig5_${TAG}_ bash submission/scripts/figures/make_fig5_panels.sh
log "panels done"
FIG5_ZOOM_OUTDIR=$W/out/fig FIG5_ZOOM_REL=data/fig5_rel131_$C.class_winners.impg_similarity.tsv.gz FIG5_ZOOM_CORR=data/fig5_${TAG}_$C.class_winners.impg_similarity.tsv.gz \
  FIG5_ZOOM_SHIFT=7731 FIG5_ZOOM_CORR_SHIFT=$CSH Rscript submission/scripts/figures/make_fig5_zoom.R
log "zoom done"
PSD_OUT=$W/out/source_data PSD_REL=data/fig5_rel131_$C.class_winners.impg_similarity.tsv.gz PSD_CORR=data/fig5_${TAG}_$C.class_winners.impg_similarity.tsv.gz \
  PSD_RUNS=data/$C.whole_genome_ribbon_runs.tsv PSD_SHIFT=7731 PSD_CORR_SHIFT=$CSH $PP/bin/python3 submission/scripts/make_pedigree_source_data.py   # not -I: it drops PYTHONPATH (openpyxl)
mkdir -p $O; cp -r $W/out/fig $W/out/source_data $O/; mkdir $O/data; cp data/fig5_${TAG}_* data/fig5_rel131_* data/$C.whole_genome_ribbon_runs.tsv $W/inputs.md5 $O/data/
ls -la $O/fig $O/source_data $O/data
log DONE
