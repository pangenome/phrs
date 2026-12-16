#!/bin/bash
# v1.3.2 fix (user 2026-12-16): long reads of every person re-aligned to the whole diploid v1.3.2 (release_v1.3.2/assemblies), as on v1.3.1.
# Diploid references fix/longref/SM.dip.fa (make_diploid_ref.sh), then two long_worker.sh workers over fix/long_list.txt
# (hifi_blood and ont_duplex of the 4 people), each winnowmap -t THREADS pinned to its own cores. Out: fix/longmap/SM.GROUP.cram.
# usage: nohup bash fix_long.sh THREADS CORES_A CORES_B > logs/fix.long.log 2>&1 &   (lambda01, in washu_v131)
set -euxo pipefail
T=$1; CA=$2; CB=$3; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; log(){ echo "[$(date -Is)] $*"; }
export ASM=release_v1.3.2/assemblies LREF=fix/longref LMAP=fix/longmap LOGP=fix.; mkdir -p fix
log "start: threads $T, cores $CA and $CB, assemblies $ASM, md5 of the release FASTA:"; for f in $ASM/*.fa.gz; do echo "$(md5sum < $f | cut -c1-32) $f"; done
cmp <(awk -F'\t' '$1 == "v1.3.2" {print $4 "\t" $8}' release_v1.3.2/manifest.tsv | sort) <(for f in $ASM/*.fa.gz; do echo -e "assemblies/$(basename $f)\t$(md5sum < $f | cut -c1-32)"; done | sort)
log "release FASTA md5 = manifest"
for SM in PAN010 PAN011 PAN027 PAN028; do [ -s $LREF/$SM.rep15.txt ] && { log "$SM reference exists"; continue; }
  taskset -c $CA bash scripts_tmp/make_diploid_ref.sh $SM 32 > logs/fix.dipref.$SM.log 2>&1; grep DONE logs/fix.dipref.$SM.log; done
printf "%s\n" "PAN010 hifi_blood" "PAN011 hifi_blood" "PAN027 hifi_blood" "PAN028 hifi_blood" "PAN010 ont_duplex" "PAN011 ont_duplex" "PAN027 ont_duplex" "PAN028 ont_duplex" > fix/long_list.txt
bash scripts_tmp/long_worker.sh fix/long_list.txt $T $CA no > logs/fix.long_worker.A.log 2>&1 & a=$!
bash scripts_tmp/long_worker.sh fix/long_list.txt $T $CB no > logs/fix.long_worker.B.log 2>&1 & b=$!
wait $a; wait $b; log "DONE: $(ls fix/longmap/*.cram | wc -l) CRAMs"
