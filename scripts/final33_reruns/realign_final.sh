#!/bin/bash
# minimap2 realignment check of site-level conversion events on the final set, as the published run (code.md 2026-11-27:
# sites_realign_check.py sample 50 30 30 seed 20261127, regions pad 1000, check with minimap2 2.30; clean = Flagger 'clean').
# Inputs: final33_reruns/final/conversion/agg (sites.events.tsv, null.events_significant.tsv, sites.sig.flagger_events.tsv),
# PAFs of lists/final.list, sequences from hprcv2.1Mb.telo_500kb_trimmed.fa.gz (samtools faidx on lambda01).
# usage (local): bash realign_final.sh OUTDIR
set -euxo pipefail
S=$1; D=$(cd "$(dirname "$0")/../conversion" && pwd); R=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns
log () { echo "[$(date '+%F %T %Z')] $*"; }
[ ! -e $S ] || { log "ERROR $S exists"; exit 1; }; mkdir -p $S/paf
log "start; minimap2 $(minimap2 --version), python $(python3 --version), numpy $(python3 -c 'import numpy; print(numpy.__version__)')"
scp -q octopus01:$R/final/conversion/agg/{sites.events.tsv,null.events_significant.tsv,sites.sig.flagger_events.tsv} $S/
python3 $D/sites_realign_check.py sample $S/sites.events.tsv $S/null.events_significant.tsv 50 30 30 20261127 $S/realign.sample.tsv
cut -f1 $S/realign.sample.tsv | tail -n +2 | sort -u | sed 's/[#:-]/_/g; s#^#hprcv2.1Mb.telo_500kb_trimmed.all-vs-#; s#$#.paf.gz#' > $S/paf.names
log "$(wc -l < $S/paf.names) PAFs needed"
ssh octopus01 "cd /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/xpF/pafset_allF001 && tar chf - \$(cat)" < $S/paf.names | tar xf - -C $S/paf
for f in $S/paf/*.gz; do gzip -t $f || { log "ERROR bad PAF copy $f"; exit 1; }; done; [ $(ls $S/paf | wc -l) -eq $(wc -l < $S/paf.names) ] || { log "ERROR PAF copy incomplete"; exit 1; }
python3 $D/sites_realign_check.py regions $S/realign.sample.tsv $S/paf 1000 $S/realign
log "$(wc -l < $S/realign.regions.txt) regions"
ssh lambda01 "samtools faidx -r /dev/stdin /moosefs/guarracino/HPRCv2/PHR_III/hprcv2.1Mb.telo_500kb_trimmed.fa.gz" < $S/realign.regions.txt > $S/realign.seqs.fa
log "$(grep -c '>' $S/realign.seqs.fa) sequences extracted"
python3 $D/sites_realign_check.py check $S/realign.sample.tsv $S/paf $S/realign.copies.tsv $S/realign.seqs.fa $(which minimap2) 1000 $S/realign
python3 - $S/realign.events.tsv $S/sites.sig.flagger_events.tsv <<'EOF'
import csv, sys, math
ev = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
fl = {(r["target"], r["start"], r["end"]): r["flagger"] for r in csv.DictReader(open(sys.argv[2]), delimiter="\t")}
def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h
print("columns:", list(ev[0]))
for clean in (False, True):
    tot = [0, 0]
    for s in ("sig_one", "sig_shared", "nonsig"):
        rows = [r for r in ev if r["stratum"] == s and (not clean or fl.get((r["target"], r["start"], r["end"])) == "clean")]
        k = sum(r["reproduced"] in ("1", "True", "yes", "REPRODUCED") for r in rows); n = len(rows)
        if s != "nonsig": tot[0] += k; tot[1] += n
        print(("clean " if clean else "all   ") + f"{s}: {k}/{n}" + (f" ({k / n:.2f}, {wilson(k, n)[0]:.2f}-{wilson(k, n)[1]:.2f})" if n else ""))
    lo, hi = wilson(*tot); print(("clean " if clean else "all   ") + f"significant: {tot[0]}/{tot[1]} ({tot[0] / tot[1]:.2f}, {lo:.2f}-{hi:.2f})")
EOF
log "done"
