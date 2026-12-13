#!/bin/bash
# Round 2 of one haplotype on a version with reassembly pieces (generalises r2_pan028.sh; 2026-12-10 for the PAN011#2 chr4 trial):
# reference from BASE_FA into v132_work/norm_r2 + make_short_ref.sh (illumina_r2), the 3 short-read sets re-aligned to this haplotype only
# (short_gpu.sh HAPS=H; GPU 3 Illumina cell, GPU 1 Element then blood), Parabricks DeepVariant, short_concord + blood_check (IG/TR/HLA mask
# of v1.3.2 must have no interval on a pieced contig), then round2.sh with BASE/ILLDIR/PIECES into v132_work/R2 (Merqury tag R2TAG; the
# other haplotype's round-2 FASTA is linked from v132_work/qv_in/round2). Restartable: existing ref, CRAMs and DV calls are skipped.
# env GPU_A, GPU_B, DV_CORES_A, DV_CORES_B, CPUSET (fq2bam cores) override the defaults; GPU_SEQ=1 runs the fq2bam one at a time.
# usage: [WAIT_FOR=LOG] bash r2_hap.sh HAP BASE_DIR R2 R2TAG   (BASE_DIR/HAP.fa and BASE_DIR/HAP.fa.report.tsv from apply_reasm.py; lambda01)
set -euxo pipefail
H=$1; BD=$2; export R2=$3 R2TAG=$4; SM=${H%#*}; HN=${H#*#}; O2=$([ $HN = 1 ] && echo 2 || echo 1)
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; export ILL=illumina_r2 ASM=v132_work/norm_r2 LOGP=r2. CPUSET=${CPUSET:-96-191} HAPS=$HN
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; BG=/gnu/store/0p13ydr7lj09jvcc7z159nyhpv1mly6g-htslib-1.14/bin/bgzip; log(){ echo "[$(date -Is)] $*"; }
mkdir -p $ASM $ILL/concord $ILL/cram $ILL/dv v132_work/qv_in/$R2
for f in fa.gz fa.gz.fai fa.gz.gzi; do ln -sfn $D/v132_work/norm/$SM#$O2.$f $ASM/$SM#$O2.$f; done
if [ ! -s $ILL/ref/$H.decoy.fa.sa ]; then $BG -@ 8 -c $BD/$H.fa > $ASM/$H.fa.gz; $S faidx $ASM/$H.fa.gz; cmp <(cut -f1,2 $ASM/$H.fa.gz.fai) <(cut -f1,2 $BD/$H.fa.fai)
  bash scripts_tmp/make_short_ref.sh $SM $HN > logs/r2.shortref.$SM.$HN.log 2>&1; log "reference built from $BD/$H.fa"; else log "reference exists, skipped"; fi
for c in $(tail -n +2 $BD/$H.fa.report.tsv | cut -f1); do [ $(awk -v c=$c '$1 == c' illumina_v132/immune/$H.mask.bed | wc -l) = 0 ] || { echo "ERROR mask intervals on $c: lift needed"; exit 1; }; done
[ -n "${WAIT_FOR:-}" ] && until grep -q "DV done" $WAIT_FOR; do sleep 120; done  # WAIT_FOR: log of another r2 chain using GPUs 1 and 3
# a staged input dir of an earlier failed run (in_fq.list) is resumed, not copied again (2026-12-12: /scratch full)
gpu(){ [ -e $ILL/cram/$H.$1.cram ] && { log "$1 CRAM exists, fq2bam skipped"; return 0; }
  local W=$(ls -d /scratch/$USER/tmp/phrs/shortgpu.$SM.$1.* 2>/dev/null | while read w; do [ -s $w/in_fq.list ] && echo $w; done | head -1)
  [ -n "$W" ] && log "$1 resumes staged input $W"; mv -f logs/r2.shortgpu.$SM.$1.log logs/r2.shortgpu.$SM.$1.prev.log 2>/dev/null || :
  bash scripts_tmp/short_gpu.sh $SM $1 $2 $2 $W > logs/r2.shortgpu.$SM.$1.log 2>&1; }
GA=${GPU_A:-3}; GB=${GPU_B:-1}  # GPU_A: Illumina cell; GPU_B: Element then blood (and the DV calls)
if [ -n "${GPU_SEQ:-}" ]; then gpu illumina_cell $GA; gpu element_cell $GB; gpu illumina_blood $GB  # GPU_SEQ=1: one fq2bam at a time (less /scratch)
else gpu illumina_cell $GA & a=$!; ( gpu element_cell $GB; gpu illumina_blood $GB ) & b=$!; wait $a; wait $b; fi; log "fq2bam done"
for src in element_cell illumina_cell illumina_blood; do
  until [ -s $ILL/cram/$H.$src.cram.crai ]; do grep -q ERROR <(grep -v "^+" logs/r2.shortpost.$SM.$src.log) && { echo "ERROR post $src"; exit 1; }; sleep 120; done
done; log "CRAMs ready"
dv(){ [ -s $ILL/dv/$H.$1.pb.vcf.gz ] && { log "$1 DV exists, skipped"; return 0; }; bash scripts_tmp/pb_dv.sh $SM $HN $1 $2 $3 > logs/r2.pbdv.$SM.$HN.$1.log 2>&1; }
DA=${DV_CORES_A:-96-127}; DB=${DV_CORES_B:-128-159}
dv element_cell $GB $DA & a=$!; dv illumina_cell $GA $DB & b=$!; wait $a; dv illumina_blood $GB $DA; wait $b; log "DV done"
V=$ILL/dv/$H
taskset -c 176-191 python3 scripts_tmp/short_concord.py $V.illumina_cell.pb.vcf.gz $V.element_cell.pb.vcf.gz $ILL/concord/$H.cell
taskset -c 176-191 python3 scripts_tmp/blood_check.py $ILL/concord/$H.cell.tsv illumina_v132/immune/$H.mask.bed $V.illumina_blood.pb.vcf.gz $V.illumina_blood.pb.g.vcf.gz $ILL/concord/$H.blood
cat $ILL/concord/$H.blood.summary.tsv
[ $R2 = round2 ] || ln -sfn $D/v132_work/qv_in/round2/$SM#$O2.fa.gz v132_work/qv_in/$R2/$SM#$O2.fa.gz  # round2 itself already holds it
BASE=$BD ILLDIR=$ILL PIECES=$BD/$H.fa.report.tsv bash scripts_tmp/round2.sh 176-191 $H
log "ALL DONE"
