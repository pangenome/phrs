#!/bin/bash
# Merqury QV of v1.3.1, v1.3.1-patch1 and v1.3.2 from one short-read source at a time (user 2026-12-11: "QV per ogni tipologia di dato").
# Sources: Element cell (meryl_all/SM.work/element.meryl) and Illumina blood (meryl_all/SM.work/SRR*.meryl, union-sum when a person
# has two runs), both made by all_meryl.sh. Illumina cell = existing tags v131/p1/v132r4, all reads = v131all/p1all/v132all.
# Waits for the all_meryl.sh process WAIT_PID of the same person (same cores), then runs one Merqury at a time (32 threads): a Merqury
# run needs up to 185 GB in /scratch (all-reads DB), so before each run it waits until /scratch has >= 400 GB free.
# usage: [TAGS="v132"] source_qv.sh SAMPLE CORES WAIT_PID   out: merqury/{v131el,p1el,v132el,v131bl,p1bl,v132bl}/SM/
set -euxo pipefail
SM=$1; C=$2; P=$3; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D
MER=/gnu/store/8zwv41mb9sgb08652jfn9s4h697550v9-meryl-1.4.1/bin/meryl; W=/scratch/guarracino/tmp/phrs/meryl_all/$SM.work; log(){ echo "[$(date -Is)] $*"; }
log "start $SM cores $C, waiting for all_meryl.sh PID $P"
while kill -0 $P 2>/dev/null; do sleep 60; done
grep -q "DONE $SM" logs/all_meryl.$SM.log || { log "ERROR all_meryl.sh $SM did not end with DONE"; exit 1; }
B=$(awk -F'\t' -v s=$SM '$2 == s && $3 == "illumina_blood" {printf "%s/%s.meryl ", w, $1}' w=$W scripts_tmp/short_runs_all.tsv)
log "element DB $W/element.meryl, blood DBs: $B"
if [ $(echo $B | wc -w) -gt 1 ]; then taskset -c $C $MER threads=16 union-sum $B output $W/blood.meryl > $W/union.blood.log 2>&1 || { tail -20 $W/union.blood.log; exit 1; }; BL=$W/blood.meryl; else BL=$(echo $B); fi
log "blood DB $BL: $($MER statistics $BL | sed -n 2,4p | tr -s ' ' | tr '\n' ';')"
run(){ while [ $(df --output=avail -B1G /scratch | tail -1) -lt 400 ]; do log "waiting: /scratch $(df --output=avail -B1G /scratch | tail -1) GB free < 400"; sleep 300; done
  MERYL_DB=$1 SLURM_CPUS_PER_TASK=32 taskset -c $C bash scripts_tmp/merqury_run.sbatch $D $SM $2 $3 > logs/source_qv.$SM.$3.log 2>&1 || { log "ERROR Merqury $3, log logs/source_qv.$SM.$3.log"; tail -20 logs/source_qv.$SM.$3.log; return 1; }; log "$3: $(tr '\t' ' ' < merqury/$3/$SM/$SM.qv | tr '\n' ';')"; }
for v in v131:norm_v131 p1:release_v1.3.1-patch1/assemblies v132:v132_work/qv_in/round4; do [[ " ${TAGS:-v131 p1 v132} " == *" ${v%%:*} "* ]] || continue  # env TAGS: versions to run
  log "Merqury ${v%%:*}el and ${v%%:*}bl on ${v#*:}"
  run $W/element.meryl ${v#*:} ${v%%:*}el; run $BL ${v#*:} ${v%%:*}bl
done
log "DONE $SM"
