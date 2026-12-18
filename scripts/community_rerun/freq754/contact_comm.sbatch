#!/bin/bash
#SBATCH -p allnodes
#SBATCH -c 16
#SBATCH --mem=128G
#SBATCH -t 1-00:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07
# Community-dependent contact statistics of the final set (pggb_final33/cascade and cascade_flank, jobs 2953894/2953895)
# rerun with a given arm partition: contact_stats.sbatch (analyze_hic_communities.py) for HG002 Hi-C, Pore-C, CiFi and CHM13 Hi-C
# at 50 and 20 kb, the 100 kb flank control (HG002, CHM13 Hi-C at 50, 20, 10 kb) and the 10 kb PHR runs, same inputs as the final runs.
# usage: sbatch contact_comm.sbatch PARTITION_TSV (arm<TAB>community, paper arm names chrN_parm) OUT_DIR (new)
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
P=$1; O=$2; [ -e $O ] && { echo "ERROR $O exists"; exit 1; }; mkdir -p $O
log () { echo "[$(date -Is)] $*"; }
F33=/moosefs/guarracino/HPRCv2/PHR_III/pggb_final33; HC=/moosefs/guarracino/HPRCv2/PHR_III/HiC; SD=$F33/cascade_in
export SIM_TSV=$F33/pggb/hprcv2.1Mb.telo_trimmed.p95.id95.final33.fa.gz.6e0e250.11fba48.645f51d.smooth.final.similarity.tsv.gz
export PHR_TSV=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/check/out/w500final33.f773342.calls.tsv
export ARM_DIST=$F33/cascade/arm_dist_matrix.tsv SEQ_COMMS=$P
log "host $(hostname); partition $P md5 $(md5sum < $P | cut -c1-32); $(tail -n +2 $P | wc -l) arms, $(tail -n +2 $P | cut -f2 | sort -u | wc -l) communities"
declare -A MC=([HG002_hic]=$HC/HG002/hicpro_output/cool/HG002.mcool [HG002_porec]=$HC/HG002/porec_output/porec.mcool
  [HG002_cifi]=$HC/HG002/cifi_output/cifi.mcool [CHM13_hic]=$HC/CHM13/hicpro_output/cool/CHM13.mcool)
declare -A SM=([HG002_hic]=HG002 [HG002_porec]=HG002_porec [HG002_cifi]=HG002_cifi [CHM13_hic]=CHM13)
run () { log "start $*"; bash $SD/contact_stats.sbatch "$@" > $O/log.$(basename ${@: -1}).txt 2>&1; log "end ${@: -1}"; }
pids=""
for k in HG002_hic HG002_porec HG002_cifi CHM13_hic; do g=${k%%_*}; for r in 50000 20000; do
  run --sample ${SM[$k]} --matrix ${MC[$k]} --resolution $r --fai $HC/$g/$g.fa.gz.fai --out $O/stats_${k}_$r & pids="$pids $!"
done; done
for p in $pids; do wait $p; done; pids=""
for g in HG002 CHM13; do for r in 50000 20000 10000; do
  ( export EXTRA="--flanking-kb 100"; run --sample $g --matrix $HC/$g/hicpro_output/cool/$g.mcool --resolution $r --fai $HC/$g/$g.fa.gz.fai --out $O/flank_${g}_hic_$r ) & pids="$pids $!"
done
  run --sample $g --matrix $HC/$g/hicpro_output/cool/$g.mcool --resolution 10000 --fai $HC/$g/$g.fa.gz.fai --out $O/phr_${g}_hic_10000 & pids="$pids $!"
done
for p in $pids; do wait $p; done
for f in $O/*/*_global_test.tsv; do log "$f: $(tr '\n' ' ' < $f)"; done
log "done: $O"
