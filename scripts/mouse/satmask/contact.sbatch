#!/bin/bash
#SBATCH -J satmask_contact
#SBATCH -p allnodes
#SBATCH -c 4
#SBATCH --mem=48G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask/logs/%x.%j.log
# PHR-pair contact tables (4 stages x 20/50 kb) with seqlevel_masked.py for one (mask, PHR set) combination.
# usage: sbatch contact.sbatch MASK_BED PHR_FAI SIMILARITY OUTDIR [COMPARE_DIR]
#   COMPARE_DIR: tables to compare with (the published ones, for the empty-mask regression); the job fails if they differ.
set -euxo pipefail
# Outside Slurm (lambda01): GUIX=guix binary, OUTROOT=output root for gate/mask (default the octopus paths), T=threads (call.sbatch).
BED=$1; FAI=$2; SIM=$3; O=$4; CMP=${5:-}
date; hostname; echo "mask $BED ($(wc -l < $BED) intervals) fai $FAI ($(wc -l < $FAI) PHRs) sim $SIM out $O compare ${CMP:-none}"
G=${GUIX:-/usr/local/bin/guix}; M=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T; S=$M/satmask/bin
ORIG=/moosefs/guarracino/HPRCv2/scripts/community/sequence_hic_correlation.py
mkdir -p $O; W=/scratch/guarracino/tmp/phrs/satmask_contact.${SLURM_JOB_ID:-$(hostname -s).$$}; mkdir -p $W; trap 'rm -rf $W' EXIT
ENV="python python-cooler python-numpy python-pandas python-scipy python-matplotlib"
for st in leptotene zygotene pachytene diplotene; do
  echo "$(date) $st: copy mcool"; cp $M/HiC/zuo2021_$st.mcool $W/s.mcool
  for res in 20000 50000; do
    T=$O/mouse_${st}_phr_${res}bp_seqlevel.tsv
    $G shell $ENV -- python3 $S/seqlevel_masked.py --orig $ORIG --similarity $SIM --fai $FAI --matrix $W/s.mcool \
      --resolution $res --mask-bed $BED --min-sat-frac 0.5 --output $T 2> $O/mouse_${st}_phr_${res}bp.log
    tail -2 $O/mouse_${st}_phr_${res}bp.log
    if [ -n "$CMP" ]; then
      $G shell python python-pandas python-numpy -- python3 - $T $CMP/mouse_${st}_phr_${res}bp_seqlevel.tsv <<'PY'
import sys, pandas as pd, numpy as np
a = pd.read_csv(sys.argv[1], sep="\t"); b = pd.read_csv(sys.argv[2], sep="\t")
cols = list(b.columns); m = a.merge(b, on=["seq_a", "seq_b"], suffixes=("", "_p"))
d = {c: float(np.max(np.abs(m[c] - m[c + "_p"]))) for c in ("jaccard", "hic_contact_raw", "hic_contact_norm", "hic_bins")}
print(f"compare {sys.argv[1]}: rows {len(a)} vs published {len(b)}, matched {len(m)}, max abs diff {d}")
if len(a) != len(b) or len(m) != len(b) or max(d["jaccard"], d["hic_bins"]) > 0 or d["hic_contact_norm"] > 1e-12 * max(1e-30, float(b.hic_contact_norm.abs().max())):
    sys.exit("FATAL does not reproduce the published table")
PY
    fi
  done
  rm -f $W/s.mcool
done
date; echo done
