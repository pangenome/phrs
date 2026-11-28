#!/bin/bash
#SBATCH -p allnodes
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 6:00:00
# Fig. 2a inputs from a pggb graph, with the commands in the header of submission/scripts/figures/make_fig2a_pggb_layout.R:
# the odgi layout table (gzip of ...smooth.final.og.lay.tsv) and the dominant arm-level Leiden community of the PHR paths
# crossing each node (awk over the GFA P-lines with the arm assignments).
# usage: sbatch fig2a_inputs.sbatch GRAPH_PREFIX (path up to .smooth.final) ARM_ASSIGNMENTS.tsv OUT_DIR (new)
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
G=$1; A=$2; O=$3; [ -e $O ] && { echo "ERROR $O exists"; exit 1; }; mkdir -p $O
log () { echo "[$(date -Is)] $*"; }
log "host $(hostname); graph $G; assignments $A ($(wc -l < $A) lines)"
gzip -9 -c $G.og.lay.tsv > $O/fig2a_pggb_layout.og.lay.tsv.gz
log "layout: $(zcat $O/fig2a_pggb_layout.og.lay.tsv.gz | wc -l) lines"
awk -F'\t' '
  FNR==NR{ if($1!="ChromArm" && $1!="") arm2comm[$1]=$2; next }
  $1=="P"{ if(match($2,/_chr[0-9XYxy]+_[pq]arm$/)){s=substr($2,RSTART+1);sub(/arm$/,"",s);a=s}else a="?";
           c=arm2comm[a]; if(c=="")c="NA"; n=split($3,t,",");
           for(i=1;i<=n;i++){x=t[i];sub(/[+-]$/,"",x);cnt[x SUBSEP c]++} }
  END{ for(k in cnt){split(k,z,SUBSEP);v=cnt[k];if(v>b[z[1]]){b[z[1]]=v;bc[z[1]]=z[2]}}
       for(nd in b) print nd"\t"bc[nd] }' $A $G.gfa | gzip -9 > $O/fig2a_node_community.tsv.gz
log "node communities: $(zcat $O/fig2a_node_community.tsv.gz | wc -l) nodes; per community: $(zcat $O/fig2a_node_community.tsv.gz | cut -f2 | sort | uniq -c | sort -k1,1nr | tr '\n' ' ')"
ls -la $O
log "done"
