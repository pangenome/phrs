#!/bin/bash
# ED2 (copy-number ontology heatmap) on the final PHR set with a given arm partition. The V7 inference (TERM_RESULTS,
# EXACT_TERM_CONTRIBUTORS) does not use communities; we rerun only the community steps: v7.emit_community_summary,
# build_community_attribution.py and make_functional_component_heatmap.R, in a copy of the repo layout.
# usage: ed2_partition.sh V7FINAL_DIR (out.2973591/v7final) COMMUNITIES_TSV (arm<TAB>community) COMMUNITY_BLOCKS_TSV
#        CHROM_SIZES OUT_DIR (new)
set -euxo pipefail
V7F=$(realpath $1); COMM=$(realpath $2); BLOCKS=$(realpath $3); CS=$(realpath $4); O=$5
[ -e $O ] && { echo "ERROR $O exists"; exit 1; }
REPO=$(realpath $(dirname $0)/../..); E=paper_prep/_brainstorming/chm13_copy_enrichment/ontology_v7
log () { echo "[$(date -Is)] $*"; }
log "v7final $V7F; communities $COMM; blocks $BLOCKS; chrom sizes $CS; out $O"
W=$O/repo; mkdir -p $W/$E/community_attribution/functional_component_heatmap $W/data $W/submission/fig/MainFigures $W/paper_prep/figures/nj_tree_arms
cp $V7F/{TERM_RESULTS.tsv.gz,EXACT_TERM_CONTRIBUTORS.tsv.gz,V7_VALIDATION.json} $W/$E/
cp $REPO/$E/v7_copy_enrichment.py $W/$E/
cp $REPO/$E/community_attribution/{build_community_attribution.py,test_community_attribution.py} $W/$E/community_attribution/
sed "s|/moosefs/guarracino/HPRCv2/PHR_III/HiC/CHM13/chrom.sizes|$CS|" $REPO/$E/community_attribution/functional_component_heatmap/make_functional_component_heatmap.R \
  > $W/$E/community_attribution/functional_component_heatmap/make_functional_component_heatmap.R
cp $REPO/data/chm13v2.0_cytobands_allchrs.bed $W/data/
cp $COMM $W/data/hprcv2.1Mb.subtelo.arm-leiden.communities.tsv
python3 - $COMM $W/data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv <<'PY'
import sys, collections
rows = [l.split("\t") for l in open(sys.argv[1]).read().splitlines()[1:]]
arm = lambda a: a.replace("_parm", "_p").replace("_qarm", "_q")
g = collections.defaultdict(list)
for a, c in rows: g[c].append(arm(a))
lab = lambda a: a.replace("chr", "").replace("_", "")
with open(sys.argv[2], "w") as o:
    o.write("ChromArm\tCommunity\tArms\n")
    for a, c in rows: o.write(f"{arm(a)}\t{c}\t{', '.join(lab(x) for x in g[c])}\n")
print(f"assignments: {len(rows)} arms, {len(g)} communities", file=sys.stderr)
PY
cp $BLOCKS $W/submission/fig/MainFigures/community_blocks.tsv
cp $REPO/submission/fig/MainFigures/arm_order_tree.tsv $W/submission/fig/MainFigures/
cp $REPO/paper_prep/figures/nj_tree_arms/nj_tree.newick $W/paper_prep/figures/nj_tree_arms/
log "community summary"
python3 - $W/$E <<'PY'
import importlib.util, sys
from pathlib import Path
d = Path(sys.argv[1]); spec = importlib.util.spec_from_file_location("v7", d / "v7_copy_enrichment.py")
v7 = importlib.util.module_from_spec(spec); spec.loader.exec_module(v7)
assert v7.COMMUNITIES.resolve() == (d.parents[3] / "data/hprcv2.1Mb.subtelo.arm-leiden.communities.tsv").resolve(), v7.COMMUNITIES
res = list(v7.read_rows(d / "TERM_RESULTS.tsv.gz")); con = list(v7.read_rows(d / "EXACT_TERM_CONTRIBUTORS.tsv.gz"))
rec = v7.emit_community_summary(res, con, d)
print(f"results {len(res)}, contributors {len(con)}, community summary rows {len(rec)}", file=sys.stderr)
PY
log "community attribution"
(cd $W && python3 $E/community_attribution/build_community_attribution.py)
log "heatmap"
(cd $W && Rscript $E/community_attribution/functional_component_heatmap/make_functional_component_heatmap.R)
ls -la $W/$E $W/$E/community_attribution $W/$E/community_attribution/functional_component_heatmap
log done
