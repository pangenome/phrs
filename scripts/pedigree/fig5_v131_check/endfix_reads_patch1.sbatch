#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 16
#SBATCH --mem=96G
#SBATCH -t 1-00:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J endreads
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/endreads.%j.log
# Reads at the two chromosome-end fixes, on the assembly before (v1.3.1) and after (v1.3.1-patch1). Coordinates and aggregates only.
# Fixes: PAN011 h2 chr9q end_replace and PAN027 h1 chr22q tip_trim (release_v1.3.1-patch1/tables changes rows). Windows: released
# [junction - 40 kb, end), patch1 [junction - 40 kb, end) (junction = orig_start / final_start of the fix row).
# Candidate reads of the person (HiFi BAMs, ONT CRAMs, whole-genome alignments to the released diploid): records in the released window,
# records in every released region hit by the patch1 piece (minimap2 -cx asm20, >= 2 kb, +- 10 kb), and unmapped reads.
# They are mapped again to the released and to the patch1 diploid with the whole-genome parameters (HiFi minimap2 2.31 map-hifi --eqx -Y,
# ONT minimap2 2.24 map-ont -Y --secondary=no); records in the windows -> reads.tsv (sam_reads.py: label fix_tech_assembly, nm).
# out: release_v1.3.1-patch1/endfix_reads/{windows.tsv,reads.tsv} (new dir); log on stdout.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; P=$D/release_v1.3.1-patch1; O=$P/endfix_reads; T=$SLURM_CPUS_PER_TASK; FT=$D/scripts_tmp/g1_finals_patch1.tsv
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; MM=$D/scripts_tmp/minimap2-2.31/minimap2
MM2=/gnu/store/7xpn4bkg6jknk3mzdk0alkrxz5i40j8c-minimap2-2.24/bin/minimap2; SR="python3 $D/scripts_tmp/sam_reads.py"
[ -e $O ] && { echo "ERROR $O exists"; exit 1; }
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/endreads.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc at line ${LINENO}"' EXIT
log () { echo "[$(date -Is)] $*"; }; mkdir $O; log "start on $(hostname), work $W, out $O"; $MM --version; $MM2 --version
cramref () { local f=${1##*/}; echo $D/cram_refs/norm_v131.$(echo $f | cut -d. -f2).fa.gz; }
printf "fix\tsample\tcontig\trel_start\trel_end\tfin_start\tfin_end\trel_junction\tfin_junction\n" > $O/windows.tsv
HEADER=1 $SR header < /dev/null > $O/reads.tsv
for fx in end_replace:PAN011:2:chr9 tip_trim:PAN027:1:chr22; do
  IFS=: read -r step SM h ch <<< "$fx"; C="$SM#$h#$ch"; FD=$(awk -F'\t' -v s=$SM '$2 == s {print $3}' $FT)
  read -r JR JC < <(awk -F'\t' -v c="$C" -v st=$step 'NR == 1 {for (i = 1; i <= NF; i++) k[$i] = i; next} $k["contig"] == c && $k["step"] == st {print $k["orig_start"], $k["final_start"]}' $P/tables/v131p1.$SM.changes.tsv)
  LR=$(awk -F'\t' -v c="$C" '$1 == c {print $2}' norm_v131/$SM#$h.fa.gz.fai); LC=$(awk -F'\t' -v c="$C" '$1 == c {print $2}' $FD/$SM#$h.fa.gz.fai)
  RW="$C:$((JR - 40000 + 1))-$LR"; CW="$C:$((JC - 40000 + 1))-$LC"
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" $step $SM $C $((JR - 40000)) $LR $((JC - 40000)) $LC $JR $JC >> $O/windows.tsv
  [ "$($S faidx norm_v131/$SM#$h.fa.gz $C:$((JR - 1999))-$JR | tail -n +2 | tr -d '\n')" = "$($S faidx $FD/$SM#$h.fa.gz $C:$((JC - 1999))-$JC | tail -n +2 | tr -d '\n')" ] || { echo "ERROR 2 kb before the $step junction differ"; exit 1; }
  log "$step $C: released $RW, patch1 $CW (junction $JR / $JC), final $FD; 2 kb before the junction identical"
  zcat norm_v131/$SM#1.fa.gz norm_v131/$SM#2.fa.gz > $W/rel.fa; zcat $FD/$SM#1.fa.gz $FD/$SM#2.fa.gz > $W/fin.fa; REG="$RW"
  if [ $JC -lt $LC ]; then
    $S faidx $FD/$SM#$h.fa.gz "$C:$((JC + 1))-$LC" > $W/tail.fa; $MM -cx asm20 -N 50 -t $T $W/rel.fa $W/tail.fa > $W/tail.paf
    REG="$REG $(awk -F'\t' '$11 >= 2000 {a = $8 - 10000; if (a < 0) a = 0; print $6 ":" a + 1 "-" $9 + 10000}' $W/tail.paf | sort -u | tr '\n' ' ')"
  fi; log "$step candidate regions: $REG"
  dedup () { awk 'NR % 4 == 1 {k = !($1 in s); s[$1] = 1} k'; }
  for b in hifi/bam/SRR*.$SM.v131.bam; do $S view -b -F 0x900 $b $REG | $S fastq - 2> /dev/null; $S view -b -f 4 $b '*' | $S fastq - 2> /dev/null; done | dedup > $W/hifi.fq
  for b in ont_full/SRR*.$SM.v131.cram; do r=$(cramref $b); $S view -b -T $r -F 0x900 $b $REG | $S fastq - 2> /dev/null; $S view -b -T $r -f 4 $b '*' | $S fastq - 2> /dev/null; done | dedup > $W/ont.fq
  for t in hifi ont; do log "$step $t candidates: $(awk 'NR % 4 == 1' $W/$t.fq | wc -l) reads"; done
  for a in rel:$RW fin:$CW; do ref=${a%%:*}; win=${a#*:}
    $MM -ax map-hifi --eqx -Y -I 8G -t $T $W/$ref.fa $W/hifi.fq 2> $W/map.log | $S sort -@ 4 -o $W/$ref.hifi.bam -; $S index $W/$ref.hifi.bam
    $MM2 -ax map-ont -Y --secondary=no -I 8G -K 4G -t $T $W/$ref.fa $W/ont.fq 2> $W/map.log | $S sort -@ 4 -o $W/$ref.ont.bam -; $S index $W/$ref.ont.bam
    for t in hifi ont; do $S view $W/$ref.$t.bam $win | $SR ${step}_${t}_$ref; done >> $O/reads.tsv
    log "$step mapped to $ref: $(awk -F'\t' -v p=${step}_ '$1 ~ p' $O/reads.tsv | cut -f1 | sort | uniq -c | tr '\n' ' ')"; done
done
log "records: $(tail -n +2 $O/reads.tsv | cut -f1 | sort | uniq -c | tr '\n' ' ')"; log "DONE"
