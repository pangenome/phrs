#!/bin/bash
# family_hp.py for the parent -> child pairs of the pedigree (2026-12-07): PAN010 h1, h2 -> PAN027#1 (maternal); PAN011#2 -> PAN027#2 (paternal;
# PAN011#1 done by hand); PAN027 h1, h2 -> PAN028#1 and PAN028#2 (PAN028's maternal copy per chromosome is not assumed: the 2 kb flank
# origin of each run tells which copy came from PAN027). Waits for the parent's rule.tsv (short_chain.sh) and the child's Parabricks DONE lines.
# usage: bash family_all.sh CORES PARALLEL   (lambda01). out: illumina/concord/PARENT.family_in_CHILD.*, logs/family_hp.PARENT.CHILD.log
set -euxo pipefail
C=$1; P=$2; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
other () { echo ${1%#*}#$(( 3 - ${1#*#} )); }
one () {
  pa=$1; ch=$2; sm=${ch%#*}; h=${ch#*#}
  until [ -s illumina/concord/$pa.rule.summary.tsv ]; do echo "[$(date -Is)] waiting for $pa rule"; sleep 600; done
  for src in illumina_cell element_cell; do until grep -q -E "^\[.*\] DONE $ch.$src.pb$" logs/pbdv.$sm.$h.$src.log 2>/dev/null; do echo "[$(date -Is)] waiting for $ch $src"; sleep 600; done; done
  echo "[$(date -Is)] start $pa -> $ch"
  taskset -c $C python3 scripts_tmp/family_hp.py illumina/concord/$pa.rule.tsv $pa $(other $pa) $ch $S illumina/concord/$pa.family_in_$ch > "logs/family_hp.$pa.$ch.log" 2>&1
  echo "[$(date -Is)] DONE $pa -> $ch"; grep -E "\|" "logs/family_hp.$pa.$ch.log"
}
export -f one other; export C S
printf '%s\n' 'PAN010#1 PAN027#1' 'PAN010#2 PAN027#1' 'PAN011#2 PAN027#2' 'PAN027#1 PAN028#1' 'PAN027#1 PAN028#2' 'PAN027#2 PAN028#1' 'PAN027#2 PAN028#2' | xargs -P $P -L 1 bash -c 'one "$0" "$1"'
echo "[$(date -Is)] ALL DONE"
