# Sourced by the satmask sbatch scripts. No guix daemon on the compute nodes (socket refused 2026-12-09), so:
# R 4.5.0 (tidyverse 2.0.0, cluster 2.1.8.1, igraph 2.1.4, optparse 1.7.5) from an existing /gnu/store profile, present on octopus02
# (/gnu is node-local: the satmask jobs are pinned to octopus02, where every path below was checked); python 3.12.13 (cooler 0.10.4, numpy 1.26.4, pandas 3.0.3, scipy 1.17.1,
# matplotlib 3.8.4) from the conda env hicexplorer/3.7.4; RepeatMasker 4.2.4 (rmblastn 2.17.1, TRF 4.10.0-rc.2, HMMER 3.4, Dfam 4.0
# famdb partitions 0 and 1) from the conda env repeatmasker/4.2.4; samtools 1.19 and htslib 1.19 from the store.
RPROF=/gnu/store/0hfxwjm2jip5i3ydmyy60w44cy466283-profile
PYENV=/moosefs/guarracino/condatools/hicexplorer/3.7.4
RMENV=/moosefs/guarracino/condatools/repeatmasker/4.2.4
export PATH=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin:/gnu/store/5xl62kic8mrb9p0sdwzf1wrf1cb0ar0y-htslib-1.19/bin:$PATH
rscript() { [ -x $RPROF/bin/Rscript ] || { echo "FATAL $RPROF missing on $(hostname)"; return 1; }
  env PATH=$RPROF/bin:$PATH R_LIBS_SITE=$RPROF/site-library R_LIBS_USER=/nonexistent $RPROF/bin/Rscript "$@"; }
py() { $PYENV/bin/python3 -s -E "$@"; }
py -c 'import sys,cooler,numpy,pandas,scipy,matplotlib;print("python",sys.version.split()[0],"cooler",cooler.__version__,"numpy",numpy.__version__,"pandas",pandas.__version__,"scipy",scipy.__version__,"matplotlib",matplotlib.__version__)'
$RMENV/bin/RepeatMasker -v | head -1; samtools --version | head -1; bgzip --version | head -1
if [ -x $RPROF/bin/Rscript ]; then rscript -e 'cat(R.version.string, sapply(c("tidyverse","cluster","igraph","optparse"), function(p) paste(p, packageVersion(p))), "\n")'; else echo "R profile absent on $(hostname) (only the R steps need it)"; fi
