#!/bin/bash
# v1.3.2 end to end with the agreed rules (2026-12-02 .. 2026-12-09), from the existing short-read DeepVariant calls (on v1.3.1: illumina/dv;
# on v1.3.2: illumina_v132/dv; on PAN028#2 with the reassembly pieces: illumina_r2/dv), the long-read CRAMs and DeepVariant on v1.3.1
# (longmap, longref, longdv), the Illumina k-mers (short/meryl), the patch1 VCFs and the accepted reassembly pieces (v132_work/reasm).
# Steps (scripts in scripts_tmp, one log per step and lane in ROOT/logs/run_v132.*):
#  1 short rule per haplotype: short_concord.py, blood_check.py, hifi_check.py (HiFi, then ONT duplex for < 5 HiFi reads), short_rule.py
#  2 multi-allelic sites: multi_all.sh          3 heterozygous sites phased by the parents (children): het_phase_all.sh, het_parent_reads.py
#  4 per haplotype: apply_edits.py (short) -> edit_mapq.sh -> edit_longdv.py -> long_only.py -> edit_kmers.py -> apply_edits.py full
#  5 accepted reassembly pieces: apply_reasm.py            6 short-read candidates left on v1.3.2 (mask lifted, short_concord, blood_check)
#  7 round 2: round2.sh (BASE = reassembled haplotype where a piece exists)
#  8 round 3: round3.sh (candidates round 2 could not lift to v1.3.1; long reads re-aligned to the base around them; same rule), then
#    round-2 + round-3 edits applied together on the base -> v132_work/round3/HAP.fa
#  9 round 4: round4.sh (repeat indels without blood confirmation that the relatives' long-read assemblies and reads confirm: rel_check.py,
#    rel_round.py), then round-2 + round-3 + round-4 edits applied together on the base -> v132_work/round4/HAP.fa
# 10 convergence: local_round.py on every haplotype with round-2/3/4 edits (reads +- 3 kb of each edit re-aligned to the corrected sequence,
#    DeepVariant, 3-source hom-alt candidates within 1 kb); 0 new candidates = converged, else stop with the list (another round is needed)
# 11 md5 of every assembly (Merqury per person runs inside round2.sh / round3.sh / round4.sh when QV=1); env LOOP_GPU (default 3)
# The short-read re-alignments of steps 6-7 (short_gpu.sh, pb_dv.sh; GPU) are not run here: their DV calls must exist (checked first).
# usage: run_v132.sh ROOT CORES_1 CORES_2 CORES_3 CORES_4 [QV=1]   (lambda01; ROOT = washu_v131, or a check dir made by run_v132_check.sh)
# env FROM=N: start at step N (outputs of the earlier steps must be in ROOT).
set -euxo pipefail
R=$1; CS=("$2" "$3" "$4" "$5"); QV=${6:-1}; F=${FROM:-1}; cd $R; export WD=$R QV
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; BC=/gnu/store/2vhd0r98x47gy8fcn4dnq7vq9ybnmm4w-bcftools-1.21/bin/bcftools
BG=/gnu/store/0p13ydr7lj09jvcc7z159nyhpv1mly6g-htslib-1.14/bin/bgzip; L=logs/run_v132; mkdir -p logs illumina/concord v132_work/{short,mapq,longdv,long_only,full,reasm_applied,round2,round3,round4,rel_check}
log(){ echo "[$(date -Is)] $*"; }
LANES=("PAN010#1 PAN010#2" "PAN011#1 PAN011#2" "PAN027#1 PAN027#2" "PAN028#1 PAN028#2")
PIECE=$(tail -n +2 v132_work/reasm/accepted.tsv | cut -f1 | sort -u | tr '\n' ' ')
log "start ROOT $R cores ${CS[*]} QV $QV from step $F; haplotypes with reassembly pieces: $PIECE"
for h in ${LANES[*]}; do SM=${h%#*}
  for f in illumina/dv/$h.{illumina_cell,element_cell,illumina_blood}.pb.vcf.gz illumina/dv/$h.illumina_blood.pb.g.vcf.gz illumina/ref/$h.decoy.fa illumina/cram/$h.element_cell.cram \
    illumina/immune/$h.mask.bed longmap/$SM.{hifi_blood,ont_duplex}.cram longref/$SM.dip.fa longdv/$SM.{hifi_blood,ont_duplex}.pb.vcf.gz \
    illumina_v132/dv/$h.{illumina_cell,element_cell,illumina_blood}.pb.vcf.gz illumina_v132/cram/$h.element_cell.cram short/meryl/$SM.k21.meryl \
    release_v1.3.1-patch1/for_collaborators/${SM}_hap${h#*#}.v1.3.1_to_patch1.vcf.gz v132_work/reasm/accepted.tsv; do [ -s $f ] || { echo "ERROR missing input $f"; exit 1; }; done
done
lanes(){ local fn=$1 i p P=(); for i in 0 1 2 3; do ( for h in ${LANES[$i]}; do $fn $h ${CS[$i]}; done ) > $L.$fn.$i.log 2>&1 & P+=($!); done
  for p in ${P[*]}; do wait $p || { echo "ERROR step $fn, see $L.$fn.*.log"; exit 1; }; done; log "step $fn DONE"; }
short1(){ local H=$1 C=$2 SM=${1%#*} O=illumina/concord V=illumina/dv/$1; log "short rule $H"
  taskset -c $C python3 scripts_tmp/short_concord.py $V.illumina_cell.pb.vcf.gz $V.element_cell.pb.vcf.gz $O/$H.cell
  taskset -c $C python3 scripts_tmp/blood_check.py $O/$H.cell.tsv illumina/immune/$H.mask.bed $V.illumina_blood.pb.vcf.gz $V.illumina_blood.pb.g.vcf.gz $O/$H.blood
  taskset -c $C python3 scripts_tmp/hifi_check.py $O/$H.blood.tsv longmap/$SM.hifi_blood.cram longref/$SM.dip.fa $S $O/$H.hifi_blood
  awk -F'\t' 'NR == 1 || ($12 == 1 && $8 >= 20 && $10 >= 20 && $NF == "long_low")' $O/$H.hifi_blood.tsv | cut -f1-16 > $O/$H.longlow.tsv
  taskset -c $C python3 scripts_tmp/hifi_check.py $O/$H.longlow.tsv longmap/$SM.ont_duplex.cram longref/$SM.dip.fa $S $O/$H.longlow.ont
  taskset -c $C python3 scripts_tmp/short_rule.py $O/$H.hifi_blood.tsv $O/$H.longlow.ont.tsv illumina/ref/$H.decoy.fa $S $O/$H.rule; log "DONE short rule $H"; }
full4(){ local H=$1 C=$2; log "apply $H"
  taskset -c $C python3 scripts_tmp/apply_edits.py $H $S $BC $BG v132_work/short
  bash scripts_tmp/edit_mapq.sh $H $C
  taskset -c $C python3 scripts_tmp/edit_longdv.py $H $BC v132_work/longdv/$H.tsv > v132_work/longdv/$H.summary.tsv
  taskset -c $C python3 scripts_tmp/long_only.py $H $BC v132_work/long_only/$H
  taskset -c $C python3 scripts_tmp/edit_kmers.py $H v132_work/long_only/$H.vcf.gz v132_work/short/$H.v131.own.fa v132_work/long_only/$H.kmers > /dev/null
  taskset -c $C python3 scripts_tmp/apply_edits.py $H $S $BC $BG v132_work/full full; log "DONE apply $H"; }
left6(){ local H=$1 C=$2 I=illumina_v132; [[ " $PIECE " == *" $1 "* ]] && I=illumina_r2; local V=$I/dv/$H; mkdir -p $I/concord $I/immune; log "left on v1.3.2 $H ($I)"
  python3 - $H $I <<'PY'
import sys
H, I = sys.argv[1:3]; B = {}; c = None
for x in open(f"v132_work/full/{H}.chain"):
    x = x.split()
    if not x: continue
    if x[0] == "chain": c = x[2]; t, q = int(x[5]), int(x[10]); B[c] = []; continue
    n = int(x[0]); B[c].append((t, t + n, q))
    if len(x) == 3: t += n + int(x[1]); q += n + int(x[2])
def lift(c, p):  # 0-based v1.3.1 -> v1.3.2; in a gap: start of the next block (same as v132_count.sh)
    for a, b, q in B[c]:
        if p < b: return q + max(0, p - a)
    a, b, q = B[c][-1]; return q + b - a
P = {l.split("\t")[1] for l in open("v132_work/reasm/accepted.tsv") if l.startswith(H + "\t")}  # reassembled contigs
with open(f"{I}/immune/{H}.mask.bed", "w") as f:
    for l in open(f"illumina/immune/{H}.mask.bed"):
        x = l.rstrip("\n").split("\t")
        if x[0] in P: sys.exit(f"ERROR mask interval on a reassembled contig {x[0]}: lift through the piece needed")
        f.write("\t".join([x[0], str(lift(x[0], int(x[1]))), str(lift(x[0], int(x[2])))] + x[3:]) + "\n")
PY
  taskset -c $C python3 scripts_tmp/short_concord.py $V.illumina_cell.pb.vcf.gz $V.element_cell.pb.vcf.gz $I/concord/$H.cell
  taskset -c $C python3 scripts_tmp/blood_check.py $I/concord/$H.cell.tsv $I/immune/$H.mask.bed $V.illumina_blood.pb.vcf.gz $V.illumina_blood.pb.g.vcf.gz $I/concord/$H.blood; log "DONE left $H"; }
round7(){ local H=$1 C=$2
  if [[ " $PIECE " == *" $H "* ]]; then BASE=v132_work/reasm_applied ILLDIR=illumina_r2 PIECES=v132_work/reasm_applied/$H.fa.report.tsv bash scripts_tmp/round2.sh $C $H
  else bash scripts_tmp/round2.sh $C $H; fi; }
[ $F -le 1 ] && lanes short1
[ $F -le 2 ] && log "step multi" && bash scripts_tmp/multi_all.sh ${CS[0]},${CS[1]} 16 > $L.multi.log 2>&1
[ $F -le 3 ] && log "step het" && for t in "PAN027#1 PAN010#1 PAN010#2" "PAN027#2 PAN011#1 PAN011#2" "PAN028#1 PAN027#1 PAN027#2" "PAN028#2 PAN027#1 PAN027#2"; do set -- $t
  bash scripts_tmp/het_phase_all.sh ${CS[0]},${CS[1]} 16 "$1" "$2" "$3" >> $L.het.log 2>&1
  taskset -c ${CS[0]},${CS[1]} python3 scripts_tmp/het_parent_reads.py "$1" "$2" "$3" $S "illumina/concord/$1.het_parent_reads" >> $L.het.log 2>&1; done
[ $F -le 4 ] && lanes full4
[ $F -le 5 ] && for h in $PIECE; do log "reassembly pieces $h"; python3 scripts_tmp/apply_reasm.py $h v132_work/reasm_applied/$h.fa; $S faidx v132_work/reasm_applied/$h.fa; done
for h in $PIECE; do for f in illumina_r2/dv/$h.{illumina_cell,element_cell,illumina_blood}.pb.vcf.gz illumina_r2/cram/$h.element_cell.cram; do [ -s $f ] || { echo "ERROR missing input $f (r2_pan028.sh)"; exit 1; }; done; done
[ $F -le 6 ] && lanes left6
[ $F -le 7 ] && lanes round7
if [ $F -le 8 ]; then log "step round3"; P=(); for i in 0 1 2 3; do bash scripts_tmp/round3.sh ${CS[$i]} ${LANES[$i]} > $L.round3.$i.log 2>&1 & P+=($!); done
  for p in ${P[*]}; do wait $p; done; log "step round3 DONE"; fi
if [ $F -le 9 ]; then log "step round4"; P=(); for i in 0 1 2 3; do bash scripts_tmp/round4.sh ${CS[$i]} ${LANES[$i]} > $L.round4.$i.log 2>&1 & P+=($!); done
  for p in ${P[*]}; do wait $p; done; log "step round4 DONE"; fi
mkdir -p v132_work/converge; printf "hap\tbase\tedits\tfinal\tilldir\n" > v132_work/converge/spec.tsv
for h in ${LANES[*]}; do [ $(zcat v132_work/round4/$h.final.vcf.gz | grep -vc "^#") -gt 0 ] || continue
  if [[ " $PIECE " == *" $h "* ]]; then b=v132_work/reasm_applied; i=illumina_r2; else b=v132_work/full; i=illumina_v132; fi
  printf "%s\t%s/%s.fa\tv132_work/round4/%s.final.vcf.gz\tv132_work/round4/%s.fa\t%s\n" $h $b $h $h $h $i >> v132_work/converge/spec.tsv; done
python3 scripts_tmp/local_round.py v132_work/converge/spec.tsv v132_work/converge/local ${LOOP_GPU:-3} ${CS[0]} > $L.converge.log 2>&1
n=$(awk -F'\t' 'NR > 1 && $9 == "no"' v132_work/converge/local/candidates.tsv | wc -l); cat v132_work/converge/local/summary.tsv
[ $n = 0 ] || { echo "ERROR not converged: $n new candidates around the round-2/3/4 edits (v132_work/converge/local/candidates.tsv); run another round on them"; exit 1; }
log "converged: 0 new candidates around the round-2/3/4 edits"
md5sum v132_work/full/*#?.fa v132_work/reasm_applied/*.fa v132_work/round2/*#?.fa v132_work/round3/*#?.fa v132_work/round4/*#?.fa > v132_work/md5.assemblies.txt; cat v132_work/md5.assemblies.txt
log "ALL DONE"
