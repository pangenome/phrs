#!/bin/bash
# v1.3.2 round 2 for PAN028#2 on the version with the accepted reassembly pieces (user 2026-12-09): reference (norm_r2 + make_short_ref.sh),
# the 3 short-read sets re-aligned to haplotype 2 only (short_gpu.sh HAPS=2; GPU 3 Illumina cell, GPU 1 Element then blood), Parabricks
# DeepVariant (pb_dv.sh), short_concord.py + blood_check.py (IG/TR/HLA mask of v1.3.2: no interval on chrX or chr19, so the pieces do not
# move it), then round2.sh with BASE/ILLDIR/PIECES (Merqury v132r2 PAN028 when PAN028#1 is in v132_work/qv_in/round2).
# Restartable: the reference, a source's fq2bam and a DV call are skipped when their output exists (2026-12-10: the first run stopped in
# short_post.sh because illumina_r2/cram did not exist; the posts were rerun on the kept scratch dirs).
# usage: bash r2_pan028.sh   (lambda01; log logs/r2.pan028.log)
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; export ILL=illumina_r2 ASM=v132_work/norm_r2 LOGP=r2. CPUSET=96-191 HAPS=2
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; H=PAN028#2; log(){ echo "[$(date -Is)] $*"; }
mkdir -p $ASM $ILL/concord $ILL/cram $ILL/dv
for f in fa.gz fa.gz.fai fa.gz.gzi; do ln -sfn $D/v132_work/norm/PAN028#1.$f $ASM/PAN028#1.$f; done
cp v132_work/qv_in/reasm/$H.fa.gz $ASM/; $S faidx $ASM/$H.fa.gz
cmp <(cut -f1,2 $ASM/$H.fa.gz.fai) <(cut -f1,2 v132_work/reasm_applied/$H.fa.fai); log "reference input = v132_work/reasm_applied/$H.fa"
[ $(grep -c -E "#chrX|#chr19" illumina_v132/immune/$H.mask.bed) = 0 ] || { echo "ERROR mask intervals on chrX/chr19: lift needed"; exit 1; }
[ -s $ILL/ref/$H.decoy.fa.sa ] && log "reference exists, skipped" || { bash scripts_tmp/make_short_ref.sh PAN028 2 > logs/r2.shortref.PAN028.2.log 2>&1; log "reference built"; }
gpu(){ [ -e $ILL/cram/$H.$1.cram ] && { log "$1 CRAM exists, fq2bam skipped"; return 0; }; bash scripts_tmp/short_gpu.sh PAN028 $1 $2 $2 > logs/r2.shortgpu.PAN028.$1.log 2>&1; }
gpu illumina_cell 3 & a=$!
( gpu element_cell 1; gpu illumina_blood 1 ) & b=$!
wait $a; wait $b; log "fq2bam done"
for src in element_cell illumina_cell illumina_blood; do
  until [ -s $ILL/cram/$H.$src.cram.crai ]; do grep -q ERROR <(grep -v "^+" logs/r2.shortpost.PAN028.$src.log) && { echo "ERROR post $src"; exit 1; }; sleep 120; done
done; log "CRAMs ready"
dv(){ [ -s $ILL/dv/$H.$1.pb.vcf.gz ] && { log "$1 DV exists, skipped"; return 0; }; bash scripts_tmp/pb_dv.sh PAN028 2 $1 $2 $3 > logs/r2.pbdv.PAN028.2.$1.log 2>&1; }
dv element_cell 1 96-127 & a=$!; dv illumina_cell 3 128-159 & b=$!
wait $a; dv illumina_blood 1 96-127; wait $b; log "DV done"
V=$ILL/dv/$H
taskset -c 176-191 python3 scripts_tmp/short_concord.py $V.illumina_cell.pb.vcf.gz $V.element_cell.pb.vcf.gz $ILL/concord/$H.cell
taskset -c 176-191 python3 scripts_tmp/blood_check.py $ILL/concord/$H.cell.tsv illumina_v132/immune/$H.mask.bed $V.illumina_blood.pb.vcf.gz $V.illumina_blood.pb.g.vcf.gz $ILL/concord/$H.blood
cat $ILL/concord/$H.blood.summary.tsv
until [ -s v132_work/qv_in/round2/PAN028#1.fa.gz ] && grep -q "ALL DONE" logs/round2.PAN027_028.log; do sleep 120; done
BASE=v132_work/reasm_applied ILLDIR=$ILL PIECES=v132_work/reasm_applied/$H.fa.report.tsv bash scripts_tmp/round2.sh 176-191 $H
log "ALL DONE"
