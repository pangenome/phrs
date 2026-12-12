#!/bin/bash
#SBATCH -J f33agg
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -t 04:00:00
#SBATCH -p allnodes
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# Aggregation of the conversion scans in OUTDIR (conv.sbatch) with the published steps (code.md "Gene-conversion scan"):
# conversion_aggregate.py, conversion_flagger_overlap.py on the 2 kb tracts, conversion_sites_aggregate.py, sites_cluster_null.py
# --events, significant events as tracts (open events dropped, n_other_individuals = n_individuals_locus - 1, the rule that
# reproduces the published sites.*.as_tracts.tsv), conversion_flagger_overlap.py on them, sites_flagger_events.py, and
# partition_impact.py conv with the 213-seed and the 754-seed partitions.
# usage: sbatch -o LOG agg.sbatch OUTDIR K15_TSV
set -euxo pipefail
OUT=$1; K15=$2; R=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns; FL=/moosefs/guarracino/HPRCv2/PHR_III/conversion/flagger/bed
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
log () { echo "[$(date '+%F %T %Z')] $*"; }
[ ! -e $OUT/agg ] || { log "ERROR $OUT/agg exists, never overwrite"; exit 1; }
log "host $(hostname); $OUT: $(ls $OUT/scan | grep -c bins.tsv) scan chunks, $(ls $OUT/sites | grep -c power.tsv) site chunks; K15 $K15 (md5 $(md5sum < $K15 | cut -c1-32)); flagger $FL ($(ls $FL | wc -l) BEDs)"
[ $(ls $OUT/scan | grep -c 'bins.tsv$') -eq 200 ] && [ $(ls $OUT/sites | grep -c 'power.tsv$') -eq 200 ] || { log "ERROR not 200 chunks"; exit 1; }
W=/scratch/guarracino/tmp/final33_reruns/agg.$SLURM_JOB_ID; mkdir -p $W/agg; trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
cd $W/agg
$PY $R/scripts/conversion_aggregate.py --chunks $OUT/scan --communities $K15 --out all 2> all.log; cat all.log
$PY $R/scripts/conversion_flagger_overlap.py --flagger-dir $FL --chunks $OUT/scan --tracts all.tracts.tsv --communities $K15 --out all.flagger.tsv 2> all.flagger.log; cat all.flagger.log; grep ALL all.flagger.tsv
$PY $R/scripts/conversion_sites_aggregate.py --chunks $OUT/sites --communities $K15 --bin-tracts all.tracts.tsv --out sites 2> sites.log; cat sites.log
$PY $R/scripts/sites_cluster_null.py $OUT/sites $K15 null --events sites.events.tsv 2> null.log; cat null.log
$PY - null.events_significant.tsv sites.sig.as_tracts.tsv <<'PYEOF'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t")); kept = [r for r in rows if r["cls"] != "open"]
with open(sys.argv[2], "w") as fo:
    fo.write("target\tstart\tend\tcommunity\tn_other_individuals\tcls\n")
    for r in kept: fo.write(f"{r['target']}\t{r['start']}\t{r['end']}\t{r['community']}\t{int(r['n_individuals_locus']) - 1}\t{r['cls']}\n")
print(f"significant events {len(rows)}, as tracts {len(kept)}, open dropped {len(rows) - len(kept)}", file=sys.stderr)
PYEOF
$PY $R/scripts/conversion_flagger_overlap.py --flagger-dir $FL --chunks $OUT/scan --tracts sites.sig.as_tracts.tsv --communities $K15 --out sites.sig.flagger.tsv 2> sites.sig.flagger.log; cat sites.sig.flagger.log; grep ALL sites.sig.flagger.tsv
$PY $R/scripts/sites_flagger_events.py $FL null.events_significant.tsv sites.sig.flagger_events.tsv 2> sites.sig.flagger_events.log; cat sites.sig.flagger_events.log
# the submission partition (213 of 1,000 seeds) left data/ on 2026-12-12, replaced by the 754-seed one: read it from git
git -C $R show cdd53c0:data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv > k15_seed213.tsv
$PY $R/scripts/partition_impact.py conv k15_seed213.tsv $R/data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv all.arm.tsv > partition_conv.tsv 2> partition_conv.log; cat partition_conv.tsv
cp -r $W/agg $OUT/.agg.part && mv $OUT/.agg.part $OUT/agg
log "done: $(ls $OUT/agg | tr '\n' ' ')"
