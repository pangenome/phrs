#!/bin/bash
# v1.3.2 local reassembly TEST (user 2026-12-08: design + test, apply nothing). One region of one haplotype:
# reads = primary + supplementary + secondary HiFi blood, ONT duplex, ONT adaptive sampling aligned (all-to-all, longmap/) to
# the region +- PAD on HAP and to the same coordinates +- PAD on the sister haplotype (homologous end regions); hifiasm 0.25 (HiFi) and
# flye 2.9.7 --nano-hq (ONT); contigs aligned (minimap2 2.28 asm5) to the HAP window; report which contig spans the region with >= 5 kb flanks.
# FLYE_TIMEOUT (s, default 5400): flye is stopped after it (2026-12-09: flye ran > 2 h in satellite windows and failed); the region then fails.
# UL=1: hifiasm also takes the ONT adaptive-sampling + duplex reads as --ul (bridges HiFi breaks); output dir gets .ul
# usage: reasm_local.sh HAP CHR START END PAD CORES   out: v132_work/reasm/HAP.CHR.START-END/
set -euxo pipefail
H=$1; CH=$2; S=$3; E=$4; P=$5; C=$6; SM=${H%#*}; N=${H#*#}; O2=$([ $N = 1 ] && echo 2 || echo 1)
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D
ST=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; MM=/gnu/store/rsmc9kvv071g67513m76pxxqvsvc8p4n-minimap2-2.28/bin/minimap2
# lambda01 has apptainer (runs the .sif); tux/octopus have singularity 2.6.1, which cannot read .sif, so it runs the same image unpacked
# (apptainer build --sandbox containers/X.sandbox containers/X.sif, plus empty /moosefs and /scratch bind points; same versions checked).
CR=$(command -v apptainer || command -v singularity) || { echo "ERROR no apptainer or singularity on $(hostname)"; exit 1; }; I=$([ ${CR##*/} = apptainer ] && echo sif || echo sandbox)
HA="$CR exec -B /moosefs,/scratch containers/hifiasm_0.25.0.$I"; FL="$CR exec -B /moosefs,/scratch containers/flye_2.9.7.$I"
U=${UL:-0}; O=v132_work/reasm/$H.$CH.$S-$E$([ $U = 1 ] && echo .ul); mkdir -p $O /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/reasm.XXXX); trap 'rm -rf $W' EXIT
log(){ echo "[$(date -Is)] $*"; }
a=$((S - P < 1 ? 1 : S - P)); b=$((E + P))
log "start $H $CH:$S-$E on $(hostname) ($CR $I, cores $C) pad $P window $a-$b; sister $SM#$O2#$CH; hifiasm $($HA hifiasm --version), flye $($FL flye --version)"
for t in hifi_blood ont_duplex ont_as; do
  for h in $H $SM#$O2; do taskset -c $C $ST view -F 0x4 -T longref/$SM.dip.fa longmap/$SM.$t.cram "$h#$CH:$a-$b" | cut -f1; done | sort -u > $W/$t.names
  taskset -c $C $ST view -F 0x4 -T longref/$SM.dip.fa -b longmap/$SM.$t.cram "$H#$CH:$a-$b" "$SM#$O2#$CH:$a-$b" | $ST fastq -F 0x900 - 2>/dev/null > $W/$t.fq
  log "$t: $(wc -l < $W/$t.names) read names, $(( $(wc -l < $W/$t.fq) / 4 )) primary reads in fastq"
done
taskset -c $C $ST faidx longref/$SM.dip.fa "$H#$CH:$a-$b" > $O/window.fa
taskset -c $C $HA hifiasm -t 16 -o $W/ha $([ $U = 1 ] && echo --ul $W/ont_as.fq,$W/ont_duplex.fq) $W/hifi_blood.fq > $W/ha.log 2>&1
for p in bp.hap1 bp.hap2 bp.p; do f=$W/ha.$p.p_ctg.gfa; [ $p = bp.p ] && f=$W/ha.bp.p_ctg.gfa; [ -s $f ] && awk '/^S/{print ">"$2"\n"$3}' $f > $O/hifiasm.$p.fa && log "hifiasm $p: $(grep -c '>' $O/hifiasm.$p.fa) contigs"; done
# ONT duplex only: on 2026-12-09 flye on duplex + adaptive-sampling reads (1,609 reads, max 465 kb) stayed > 2 h at 90% of 'Aligning reads to the graph'
cp $W/ont_duplex.fq $W/ont.fq
taskset -c $C timeout ${FLYE_TIMEOUT:-5400} $FL flye --nano-hq $W/ont.fq --genome-size $((b - a)) -o $W/flye -t 16 > $W/flye.log 2>&1 && cp $W/flye/assembly.fasta $O/flye.fa && log "flye: $(grep -c '>' $O/flye.fa) contigs" || { cp $W/flye.log $O/; log "ERROR flye failed, see $O/flye.log"; exit 1; }
cp $W/ha.log $O/; [ -f $W/flye.log ] && cp $W/flye.log $O/
for f in $O/hifiasm.*.fa $O/flye.fa; do [ -s $f ] || continue
  taskset -c $C $MM -t 16 -cx asm5 --cs $O/window.fa $f 2> /dev/null > ${f%.fa}.paf
  log "$(basename $f): alignments to the window (query, qlen, qstart, qend, strand, tstart, tend, matches, block, NM):"
  awk -v o=$((S - a)) -v l=$((E - S)) 'BEGIN{OFS="\t"} {nm=""; for(i=13;i<=NF;i++) if($i~/^NM:i:/) nm=substr($i,6); span=($8<=o-5000 && $9>=o+l+5000)?"SPANS_5kb_flanks":""; print $1,$2,$3,$4,$5,$8,$9,$10,$11,nm,span}' ${f%.fa}.paf | sort -k8,8nr | head -8
done
log "DONE"
