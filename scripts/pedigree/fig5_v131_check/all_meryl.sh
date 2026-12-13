#!/bin/bash
# k=21 read k-mer database of one person from all short reads (user 2026-12-11, option 1: QV not lowered by Illumina-only coverage gaps):
# Illumina cell (short/meryl/SM.k21.meryl, the Merqury database so far) + Element cell (short/element/SRR/*.fastq.gz) + Illumina blood
# (short/sra/SRR.sra, fastq-dump --split-spot); runs per source from scripts_tmp/short_runs_all.tsv (as the CRAMs). meryl 1.4.1 union-sum.
# Then Merqury (merqury_run.sbatch, MERYL_DB) on v1.3.1 (norm_v131), v1.3.1-patch1 (release_v1.3.1-patch1/assemblies), v1.3.2 (v132_work/qv_in/round4).
# usage: [TAGS="v132"] all_meryl.sh SAMPLE CORES   out: /scratch/guarracino/tmp/phrs/meryl_all/SM.k21.all.meryl, merqury/{v131all,p1all,v132all}/SM/
set -euxo pipefail
SM=$1; C=$2; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; T=$(taskset -c $C nproc)
MER=/gnu/store/8zwv41mb9sgb08652jfn9s4h697550v9-meryl-1.4.1/bin/meryl; SRA=/gnu/store/sjzg68akxlirqmm9vmmhrfvxnvdx7fa7-sra-tools-2.10.6/bin
O=/scratch/guarracino/tmp/phrs/meryl_all; W=$O/$SM.work; mkdir -p $W; log(){ echo "[$(date -Is)] $*"; }
log "start $SM, cores $C ($T threads), out $O"
E=$(awk -F'\t' -v s=$SM '$2 == s && $3 == "element_cell" {print $1}' scripts_tmp/short_runs_all.tsv); B=$(awk -F'\t' -v s=$SM '$2 == s && $3 == "illumina_blood" {print $1}' scripts_tmp/short_runs_all.tsv)
[ -n "$E" ] && [ -n "$B" ] || { log "ERROR runs missing for $SM: element '$E' blood '$B'"; exit 1; }
log "element runs: $E; files: $(ls short/element/$E/*.fastq.gz | tr '\n' ' '); blood runs: $B"
taskset -c $C $MER k=21 threads=$T memory=96g count short/element/$E/*.fastq.gz output $W/element.meryl > $W/count.element.log 2>&1 || { tail -20 $W/count.element.log; exit 1; }
log "element meryl: $($MER statistics $W/element.meryl | sed -n 2,6p | tr -s ' ' | tr '\n' ';')"
DBS=(short/meryl/$SM.k21.meryl $W/element.meryl)
for r in $B; do
  taskset -c $C $SRA/fastq-dump --split-spot -Z short/sra/$r.sra 2> $W/dump.$r.log | taskset -c $C pigz -p 8 -1 > $W/$r.fq.gz
  log "$r fastq.gz $(stat -c %s $W/$r.fq.gz) bytes, dump log: $(tail -2 $W/dump.$r.log | tr '\n' ' ')"
  taskset -c $C $MER k=21 threads=$T memory=96g count $W/$r.fq.gz output $W/$r.meryl > $W/count.$r.log 2>&1 || { tail -20 $W/count.$r.log; exit 1; }
  rm $W/$r.fq.gz; DBS+=($W/$r.meryl); log "$r meryl: $($MER statistics $W/$r.meryl | sed -n 2,6p | tr -s ' ' | tr '\n' ';')"
done
taskset -c $C $MER threads=$T union-sum ${DBS[@]} output $O/$SM.k21.all.meryl > $W/union.log 2>&1 || { tail -20 $W/union.log; exit 1; }
$MER statistics $O/$SM.k21.all.meryl > $O/$SM.k21.all.stats.txt
log "union of ${DBS[*]}: $(sed -n 2,6p $O/$SM.k21.all.stats.txt | tr -s ' ' | tr '\n' ';')"
for v in v131all:norm_v131 p1all:release_v1.3.1-patch1/assemblies v132all:v132_work/qv_in/round4; do [[ " ${TAGS:-v131 p1 v132} " == *" ${v%%all:*} "* ]] || continue  # env TAGS: versions to run
  log "Merqury ${v%%:*} on ${v#*:}"
  MERYL_DB=$O/$SM.k21.all.meryl SLURM_CPUS_PER_TASK=16 taskset -c $C bash scripts_tmp/merqury_run.sbatch $D $SM ${v#*:} ${v%%:*}
  cat merqury/${v%%:*}/$SM/$SM.qv
done
log "DONE $SM"
