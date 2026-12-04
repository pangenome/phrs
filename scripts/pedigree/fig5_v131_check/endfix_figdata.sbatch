#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 32
#SBATCH --mem=160G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J endfix_fig
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/endfix_fig.%j.log
# Data for the images of the two chromosome-end fixes (v1.3.1): sequences, homology of the 9q tails, read alignments. Aggregates and read coordinates only.
# 1. seqs.fa: released and corrected PAN011 h2 chr9q (last 300 kb), released PAN011 h1/h2 chr1p (first 300 kb), released and corrected PAN027 h1 chr22q (last 40 kb).
# 2. tails_vs_released.paf: released tail (150,287 bp after the junction) and corrected tail (147,583 bp) vs the released PAN011 diploid, minimap2 asm20 -c -N 50.
# 3. reads_released.tsv: every HiFi and ONT record of the person (whole-genome alignments to own released v1.3.1 diploid) in the windows (sam_reads.py).
# 4. 9q corrected: candidate reads = primary records in the 9q windows, the chr1p windows and every corrected-tail hit (aligned >= 2 kb, +- 10 kb), plus unmapped reads;
#    mapped to the corrected and to the released PAN011 diploid with the parameters of the whole-genome runs (HiFi minimap2 2.31 map-hifi --eqx -Y;
#    ONT minimap2 2.24 map-ont -Y --secondary=no); reads_remap.tsv. Check: the released remap must place the candidates as the whole-genome alignments did.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; O=$D/corrected_release/endfix_figdata; T=$SLURM_CPUS_PER_TASK
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; MM=$D/scripts_tmp/minimap2-2.31/minimap2
MM2=/gnu/store/7xpn4bkg6jknk3mzdk0alkrxz5i40j8c-minimap2-2.24/bin/minimap2; SR="python3 $D/scripts_tmp/sam_reads.py"
W=$(mktemp -d /scratch/$USER/tmp/phrs/endfix.XXXX); trap 'rm -rf "$W"' EXIT
log () { echo "[$(date -Is)] $*"; }
mkdir $O  # new dir: fails if it exists
log "start on $(hostname), work $W, out $O"
R11=norm_v131/PAN011; C11=g1/final_v131f/PAN011/fix1.pol/norm/PAN011; R27=norm_v131/PAN027; C27=g1/final_v131d/PAN027/norm/PAN027
R9W='PAN011#2#chr9:133445036-133745035'; C9W='PAN011#2#chr9:133442357-133742356'; H19W='PAN011#1#chr9:135801079-136101078'
P1A='PAN011#1#chr1:1-300000'; P1B='PAN011#2#chr1:1-300000'; R22W='PAN027#1#chr22:48434212-48474211'; C22W='PAN027#1#chr22:48423778-48463777'
grep -P "PAN011#2#chr9\t133745035\t" $R11#2.fa.gz.fai; grep -P "PAN011#2#chr9\t133742356\t" $C11#2.fa.gz.fai
grep -P "PAN027#1#chr22\t48474211\t" $R27#1.fa.gz.fai; grep -P "PAN027#1#chr22\t48463777\t" $C27#1.fa.gz.fai
# 1 sequences
{ $S faidx $R11#2.fa.gz $R9W | sed '1s/.*/>rel_PAN011_h2_chr9q/'; $S faidx $C11#2.fa.gz $C9W | sed '1s/.*/>cor_PAN011_h2_chr9q/'
  $S faidx $R11#1.fa.gz $P1A | sed '1s/.*/>rel_PAN011_h1_chr1p/'; $S faidx $R11#2.fa.gz $P1B | sed '1s/.*/>rel_PAN011_h2_chr1p/'
  $S faidx $R27#1.fa.gz $R22W | sed '1s/.*/>rel_PAN027_h1_chr22q/'; $S faidx $C27#1.fa.gz $C22W | sed '1s/.*/>cor_PAN027_h1_chr22q/'; } > $O/seqs.fa
$S faidx $O/seqs.fa; cat $O/seqs.fa.fai
# 2 tails vs the released diploid
{ $S faidx $R11#2.fa.gz 'PAN011#2#chr9:133594749-133745035' | sed '1s/.*/>rel_tail/'; $S faidx $C11#2.fa.gz 'PAN011#2#chr9:133594774-133742356' | sed '1s/.*/>cor_tail/'; } > $W/tails.fa
zcat $R11#1.fa.gz $R11#2.fa.gz > $W/rel.fa; zcat $C11#1.fa.gz $C11#2.fa.gz > $W/cor.fa
$MM -cx asm20 --eqx -N 50 -t $T $W/rel.fa $W/tails.fa > $O/tails_vs_released.paf 2> $W/tails.log
log "tails: $(wc -l < $O/tails_vs_released.paf) PAF records"; cut -f1-12 $O/tails_vs_released.paf | sort -k1,1 -k10,10nr | head -40
# 3 released alignments in the windows
cramref () { local f=${1##*/} v p; [[ $f =~ \.(v11|v131)\.cram$ ]]; v=${BASH_REMATCH[1]}; p=$(echo $f | cut -d. -f2); echo $D/cram_refs/norm_$v.$p.fa.gz; }
HB11=$(ls hifi/bam/SRR*.PAN011.v131.bam); OC11=$(ls ont_full/SRR*.PAN011.v131.cram); HB27=$(ls hifi/bam/SRR*.PAN027.v131.bam); OC27=$(ls ont_full/SRR*.PAN027.v131.cram)
log "PAN011 HiFi: $HB11"; log "PAN011 ONT: $OC11"; log "PAN027 HiFi: $HB27"; log "PAN027 ONT: $OC27"
HEADER=1 $SR header < /dev/null > $O/reads_released.tsv
for b in $HB11; do $S view $b $R9W $H19W $P1A $P1B | $SR hifi_PAN011; done >> $O/reads_released.tsv
for b in $OC11; do $S view -T $(cramref $b) $b $R9W $H19W $P1A $P1B | $SR ont_PAN011; done >> $O/reads_released.tsv
for b in $HB27; do $S view $b $R22W | $SR hifi_PAN027; done >> $O/reads_released.tsv
for b in $OC27; do $S view -T $(cramref $b) $b $R22W | $SR ont_PAN027; done >> $O/reads_released.tsv
log "released records: $(tail -n +2 $O/reads_released.tsv | cut -f1 | sort | uniq -c | tr '\n' ' ')"
# 4 candidates for the corrected 9q
awk -F'\t' '$1 == "cor_tail" && $11 >= 2000 {a = $8 - 10000; if (a < 0) a = 0; print $6 ":" a + 1 "-" $9 + 10000}' $O/tails_vs_released.paf | sort -u > $W/hit_regions.txt
log "corrected-tail hit regions: $(wc -l < $W/hit_regions.txt)"; cat $W/hit_regions.txt
REG="$R9W $H19W $P1A $P1B $(tr '\n' ' ' < $W/hit_regions.txt)"
dedup () { awk 'NR % 4 == 1 {k = !($1 in s); s[$1] = 1} k'; }
for b in $HB11; do $S view -b -F 0x900 $b $REG | $S fastq - 2> /dev/null; $S view -b -f 4 $b '*' | $S fastq - 2> /dev/null; done | dedup > $W/hifi.fq
for b in $OC11; do r=$(cramref $b); $S view -b -T $r -F 0x900 $b $REG | $S fastq - 2> /dev/null; $S view -b -T $r -f 4 $b '*' | $S fastq - 2> /dev/null; done | dedup > $W/ont.fq
for t in hifi ont; do log "$t candidates: $(awk 'NR % 4 == 1' $W/$t.fq | wc -l) reads, $(awk 'NR % 4 == 2 {s += length($0)} END {print s}' $W/$t.fq) bp"; done
for b in $HB11; do $S view -f 4 -c $b '*'; done | awk '{s += $1} END {print "HiFi unmapped records: " s}'
HEADER=1 $SR header < /dev/null > $O/reads_remap.tsv
for ref in rel cor; do
  $MM -x map-hifi -I 8G -t $T -d $W/$ref.hifi.mmi $W/$ref.fa 2> $W/idx.$ref.hifi.log
  $MM -ax map-hifi --eqx -Y -t $T $W/$ref.hifi.mmi $W/hifi.fq 2> $W/map.$ref.hifi.log | $S sort -@ 4 -o $W/$ref.hifi.bam -; $S index $W/$ref.hifi.bam; rm $W/$ref.hifi.mmi
  $MM2 -x map-ont -I 8G -t $T -d $W/$ref.ont.mmi $W/$ref.fa 2> $W/idx.$ref.ont.log
  $MM2 -ax map-ont -Y --secondary=no -K 4G -t $T $W/$ref.ont.mmi $W/ont.fq 2> $W/map.$ref.ont.log | $S sort -@ 4 -o $W/$ref.ont.bam -; $S index $W/$ref.ont.bam; rm $W/$ref.ont.mmi
  if [ $ref = rel ]; then win=$R9W; else win=$C9W; fi
  for t in hifi ont; do $S view $W/$ref.$t.bam $win $H19W $P1A $P1B | $SR ${t}_PAN011_remap_$ref; done >> $O/reads_remap.tsv
  log "remap $ref done"
done
log "remap records: $(tail -n +2 $O/reads_remap.tsv | cut -f1 | sort | uniq -c | tr '\n' ' ')"
# check: primary records in the released 9q window, whole-genome vs candidate remap (read, start, end, mapq)
for t in hifi ont; do
  k () { awk -F'\t' -v l=$1 '$1 == l && $4 == "PAN011#2#chr9" && $5 >= 133445035 && int($3 / 256) % 2 == 0 && int($3 / 2048) % 2 == 0 {print $2, $5, $6, $7}' $O/$2 | sort; }
  a=$(k ${t}_PAN011 reads_released.tsv | wc -l); b=$(k ${t}_PAN011_remap_rel reads_remap.tsv | wc -l); s=$(comm -12 <(k ${t}_PAN011 reads_released.tsv) <(k ${t}_PAN011_remap_rel reads_remap.tsv) | wc -l)
  log "CHECK $t released 9q window primary records: whole-genome $a, candidate remap $b, identical $s"
done
ls -la $O; log "end"
