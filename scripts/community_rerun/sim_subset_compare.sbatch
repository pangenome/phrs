#!/bin/bash
#SBATCH -p allnodes
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 12:00:00
# Rows of two odgi similarity tables (the paper's graph and the graph rebuilt without the 28 ends) where both paths
# belong to the given samples (PanSN prefix, e.g. HG002# and CHM13#), then Jaccard old vs new per pair: these are the
# similarities behind the per-pair contact analyses (Fig. 4a, ED1, the Mantel tests on HG002 and CHM13).
# usage: sbatch sim_subset_compare.sbatch OLD_SIM_TSV_GZ NEW_SIM_TSV_GZ OUT_DIR (new) PREFIX [PREFIX ...]
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
OLD=$1; NEW=$2; O=$3; shift 3; [ -e $O ] && { echo "ERROR $O exists"; exit 1; }; mkdir -p $O
log () { echo "[$(date -Is)] $*"; }
P=$(printf '%s|' "$@"); P=${P%|}
for t in old new; do
  f=$([ $t = old ] && echo $OLD || echo $NEW)
  log "$t: $f ($(stat -c %s $f) bytes), prefixes $P"
  zcat $f | awk -F'\t' -v p="^($P)" 'NR==1 || ($1 ~ p && $2 ~ p)' > $O/$t.tsv
  log "$t: $(( $(wc -l < $O/$t.tsv) - 1 )) rows kept"
done
/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3 - $O <<'PY'
import sys, numpy as np
from scipy.stats import spearmanr
O = sys.argv[1]
def load(f):
    h = open(f).readline().rstrip("\n").split("\t"); j = h.index("jaccard.similarity")
    return {(x[0], x[1]): float(x[j]) for x in (l.rstrip("\n").split("\t") for l in list(open(f))[1:])}
a, b = load(f"{O}/old.tsv"), load(f"{O}/new.tsv")
k = sorted(set(a) & set(b)); x = np.array([a[i] for i in k]); y = np.array([b[i] for i in k])
off = np.array([i[0] != i[1] for i in k])
print(f"pairs old {len(a)}, new {len(b)}, common {len(k)}, only old {len(set(a) - set(b))}, only new {len(set(b) - set(a))}")
for lab, m in (("all", np.ones(len(k), bool)), ("distinct sequences", off)):
    d = np.abs(x[m] - y[m])
    print(f"{lab}: n {m.sum()}, identical {int((d == 0).sum())}, max |diff| {d.max():.6f}, mean |diff| {d.mean():.6f}, "
          f"Spearman old vs new {spearmanr(x[m], y[m])[0]:.6f}, Pearson {np.corrcoef(x[m], y[m])[0, 1]:.6f}")
i = int(np.argmax(np.abs(x - y))); print(f"largest change: {k[i]} {x[i]:.6f} -> {y[i]:.6f}")
PY
log "done"
