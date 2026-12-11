#!/bin/bash
# Fig. 2a gene label anchors from one pggb graph to another: anchor node -> CHM13 path position on the old graph -> CHM13
# genome coordinate -> offset on the CHM13 path of the same arm in the new graph (paths may be trimmed differently) -> node.
# usage: fig2a_anchor_translate.sh OLD.og NEW.og ANCHORS_TSV (community, label, node[, pref]) OUT_TSV WORKDIR
set -euxo pipefail
OD=/moosefs/guarracino/pggb_wfmash023/smoothxg/deps/odgi/bin/odgi
OLD=$1; NEW=$2; A=$3; O=$4; W=$5; mkdir -p $W
log () { echo "[$(date -Is)] $*"; }
log "old $OLD; new $NEW; anchors $A ($(wc -l < $A)); odgi $($OD version 2>&1 | head -1)"
$OD paths -i $OLD -L | grep '^CHM13#' > $W/old.paths; $OD paths -i $NEW -L | grep '^CHM13#' > $W/new.paths
log "CHM13 paths: old $(wc -l < $W/old.paths), new $(wc -l < $W/new.paths)"
cut -f3 $A | awk '{print $1",0,+"}' > $W/old.gpos
$OD position -i $OLD -G $W/old.gpos -R $W/old.paths -t 1 > $W/old.refpos
cat $W/old.refpos
grep -v '^#' $W/old.refpos | cut -f2 > $W/refpos
[ $(wc -l < $W/refpos) -eq $(wc -l < $A) ]
# old path offset -> genome coordinate -> new path offset on the path of the same arm
awk -F'\t' 'FNR==NR{ p=$1; sub(/:.*/,"",p); a=$1; sub(/.*_/,"",a); key=p"_"a; split($1,x,/[:-]/); sub(/_.*/,"",x[3]); start[key]=x[2]; name[key]=$1; next }
  { split($1,f,","); q=f[1]; p=q; sub(/:.*/,"",p); a=q; sub(/.*_/,"",a); split(q,x,/[:-]/); g=x[2]+f[2]; key=p"_"a;
    if(!(key in name)){ print "ERROR no new path for "q > "/dev/stderr"; exit 1 }
    off=g-start[key]; if(off<0){ print "ERROR anchor "q" at "g" before new path start "start[key] > "/dev/stderr"; exit 1 }
    print name[key]","off",+"; print q" "f[2]" genome "g" -> "name[key]" "off > "/dev/stderr" }' $W/new.paths $W/refpos > $W/new.query
$OD position -i $NEW -F $W/new.query -v -t 1 > $W/new.raw
cat $W/new.raw
grep -v '^#' $W/new.raw | awk -F'\t' '{split($2,a,","); print a[1]}' > $W/new.nodes
[ $(wc -l < $W/new.nodes) -eq $(wc -l < $A) ]
paste <(cut -f1,2 $A) $W/new.nodes <(cut -f4 $A) > $O
cat $O; log done
