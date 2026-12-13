#!/bin/bash
# Short-read correction candidates of the haplotypes given, rule of 2026-12-07: short_concord.py (Illumina cell + Element cell), blood_check.py
# (blood Illumina, IG/TR/HLA mask), hifi_check.py (HiFi blood), hifi_check.py on ONT duplex for rows with < 5 HiFi reads, short_rule.py.
# Waits for each input: Parabricks logs "DONE SM#H.SRC.pb", longmap/SM.{hifi_blood,ont_duplex}.stats_summary.txt (long_map.sh writes it last).
# usage: bash short_chain.sh CORES SM#H [SM#H ...]   (lambda01). out: illumina/concord/SM#H.{cell,blood,hifi_blood,longlow,longlow.ont,rule}.*
set -euxo pipefail
C=$1; shift; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; O=illumina/concord; mkdir -p $O
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; log () { echo "[$(date -Is)] $*"; }
ready () { grep -q -E "^\[.*\] DONE $1$" $2 2>/dev/null; }
for HP in "$@"; do
  SM=${HP%#*}; H=${HP#*#}; V=illumina/dv/$HP
  for src in illumina_cell element_cell illumina_blood; do until ready "$HP.$src.pb" logs/pbdv.$SM.$H.$src.log; do log "waiting for $HP $src"; sleep 600; done; done
  for t in hifi_blood ont_duplex; do until [ -s longmap/$SM.$t.stats_summary.txt ]; do log "waiting for $SM $t"; sleep 600; done; done
  log "start $HP"
  taskset -c $C python3 scripts_tmp/short_concord.py $V.illumina_cell.pb.vcf.gz $V.element_cell.pb.vcf.gz $O/$HP.cell
  taskset -c $C python3 scripts_tmp/blood_check.py $O/$HP.cell.tsv illumina/immune/$HP.mask.bed $V.illumina_blood.pb.vcf.gz $V.illumina_blood.pb.g.vcf.gz $O/$HP.blood
  taskset -c $C python3 scripts_tmp/hifi_check.py $O/$HP.blood.tsv longmap/$SM.hifi_blood.cram longref/$SM.dip.fa $S $O/$HP.hifi_blood
  awk -F'\t' 'NR == 1 || ($12 == 1 && $8 >= 20 && $10 >= 20 && $NF == "long_low")' $O/$HP.hifi_blood.tsv | cut -f1-16 > $O/$HP.longlow.tsv
  log "$HP: $(( $(wc -l < $O/$HP.longlow.tsv) - 1 )) candidates with < 5 HiFi blood reads go to ONT duplex"
  taskset -c $C python3 scripts_tmp/hifi_check.py $O/$HP.longlow.tsv longmap/$SM.ont_duplex.cram longref/$SM.dip.fa $S $O/$HP.longlow.ont
  taskset -c $C python3 scripts_tmp/short_rule.py $O/$HP.hifi_blood.tsv $O/$HP.longlow.ont.tsv illumina/ref/$HP.decoy.fa $S $O/$HP.rule
  log "DONE $HP"; cat $O/$HP.rule.summary.tsv
done
