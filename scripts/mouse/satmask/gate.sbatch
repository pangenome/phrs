#!/bin/bash
#SBATCH -J satmask_gate
#SBATCH -p allnodes
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 06:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask/logs/%x.%j.log
# Regression gate for the satellite-masked mouse rerun: rebuild, with the original scripts and arguments, the arm-level
# distance matrix (detect_communities.R, as run_mouse_1Mb_pipeline.sh step 8) and the 20/50 kb PHR-pair contact tables
# (sequence_hic_correlation.py, as mouse_seqlevel_1Mb.sh job 1692479) and compare them with the published files.
set -euxo pipefail
# Outside Slurm (lambda01): GUIX=guix binary, OUTROOT=output root for gate/mask (default the octopus paths), T=threads (call.sbatch).
date; hostname
G=${GUIX:-/usr/local/bin/guix}; DB=/moosefs/guarracino/HPRCv2; M=$DB/PHR_III/mouse_T2T; O=${OUTROOT:-$M/satmask}/gate; mkdir -p $O
SIM=$M/pggb_1Mb/mouse_1Mb_combined.paf.11fba48.e3aa42b.smooth.final.similarity.tsv.gz
FAI=$M/subtelo_1Mb/mouse.telo_trimmed.p95.id95.fa.gz.fai
REPO=${REPO:?set REPO to a checkout with data/mouse_*_seqlevel.tsv}
W=/scratch/guarracino/tmp/phrs/satmask_gate.${SLURM_JOB_ID:-$(hostname -s).$$}; mkdir -p $W; trap 'rm -rf $W' EXIT
echo "$(date) step 1: arm-level distance matrix"
$G shell r r-tidyverse r-cluster r-igraph r-optparse -- Rscript $DB/scripts/community/detect_communities.R \
  --similarity $SIM --organism mouse --level arm --output-prefix $O/mouse > $O/detect_communities.log 2>&1
$G shell python python-numpy -- python3 - $O/mouse.dist_matrix.tsv $M/similarity_1Mb/mouse.dist_matrix.tsv <<'PY'
import sys, numpy as np
def rd(p):
    r=[l.rstrip("\n").split("\t") for l in open(p)]; return r[0][1:], {(x[0],b):float(v) for x in r[1:] for b,v in zip(r[0][1:],x[1:])}
a1,d1=rd(sys.argv[1]); a2,d2=rd(sys.argv[2])
print("arms new", len(a1), "published", len(a2), "same set", set(a1)==set(a2))
diff=max(abs(d1[k]-d2[k]) for k in d2)
print("max abs difference over", len(d2), "cells:", diff)
if set(a1)!=set(a2) or diff>1e-9: sys.exit("FATAL distance matrix does not reproduce")
print("distance matrix reproduced")
PY
echo "$(date) step 2: contact tables"
for st in leptotene zygotene pachytene diplotene; do
  cp $M/HiC/zuo2021_$st.mcool $W/s.mcool
  for res in 20000 50000; do
    P=$O/mouse_${st}_phr_${res}bp
    $G shell python python-cooler python-numpy python-pandas python-scipy python-matplotlib -- python3 $DB/scripts/community/sequence_hic_correlation.py \
      --similarity $SIM --fai $FAI --matrix $W/s.mcool --resolution $res --organism mouse --hap-map 1:PATERNAL,2:MATERNAL \
      --output-prefix $P > $P.log 2>&1
    if cmp -s ${P}_seqlevel.tsv $REPO/data/mouse_${st}_phr_${res}bp_seqlevel.tsv; then echo "$st $res identical"; else
      $G shell python python-pandas python-numpy -- python3 -c "
import pandas as pd,numpy as np,sys
a=pd.read_csv('${P}_seqlevel.tsv',sep='\t');b=pd.read_csv('$REPO/data/mouse_${st}_phr_${res}bp_seqlevel.tsv',sep='\t')
print('$st $res rows',len(a),len(b))
m=a.merge(b,on=['seq_a','seq_b'],suffixes=('','_p'))
print('matched',len(m),'max rel diff contact_norm',float(np.max(np.abs(m.hic_contact_norm-m.hic_contact_norm_p)/np.maximum(np.abs(m.hic_contact_norm_p),1e-30))))
"; fi
  done
  rm -f $W/s.mcool
done
date; echo done
