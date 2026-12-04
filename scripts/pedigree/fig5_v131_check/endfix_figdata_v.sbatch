#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 32
#SBATCH --mem=160G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J endfix_v
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/endfix_v.%j.log
# Data for the images of the two chromosome-end fixes, one assembly version (v11 or v131). Aggregates and read coordinates only.
# usage: sbatch endfix_figdata_v.sbatch V J9R J9C CUT22
#   V = v11 | v131; J9R / J9C = last base kept before the PAN011 h2 chr9q end_replace, released / corrected; CUT22 = PAN027 h1 chr22q length after tip_trim
#   (all from corrected_release/nature/<version>.nature.tsv). Out: corrected_release/endfix_figdata_V/ (new):
# seqs.fa: released and corrected PAN011 h2 chr9q (last 300 kb), released PAN011 h1 chr1p (first 300 kb), PAN027 h2 chr9q of the corrected PAN027
#   assembly (last 300 kb; the copy PAN027 got from PAN011), released and corrected PAN027 h1 chr22q (last 40 kb).
# reads_released.tsv: HiFi and ONT records (whole-genome alignments to the person's own released assembly, same version) in the windows (sam_reads.py).
# reads_remap.tsv: candidate PAN011 reads (primary records in the 9q, h1 chr9q, chr1p windows and in every hit of the corrected tail, plus unmapped
#   reads) mapped to the released and to the corrected PAN011 diploid with the whole-genome parameters (HiFi minimap2 2.31 map-hifi --eqx -Y,
#   ONT minimap2 2.24 map-ont -Y --secondary=no). Check: the released remap must place the candidates as the whole-genome alignments.
# chr22q_tip_read_ends.tsv: PAN027 reads crossing the released chr22q end - 30 kb (tip_read_ends.py).
# chr22q_bins.tsv: last 30 kb of the released chr22q in 500 bp bins: TTAGGG %, merqury error k-mers released (merqury/V) and corrected (merqury/g1Vd).
set -euxo pipefail
V=$1; J9R=$2; J9C=$3; CUT22=$4
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; O=$D/corrected_release/endfix_figdata_$V; T=$SLURM_CPUS_PER_TASK
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; MM=$D/scripts_tmp/minimap2-2.31/minimap2
MM2=/gnu/store/7xpn4bkg6jknk3mzdk0alkrxz5i40j8c-minimap2-2.24/bin/minimap2; SR="python3 $D/scripts_tmp/sam_reads.py"; TE="python3 $D/scripts_tmp/tip_read_ends.py"
W=$(mktemp -d /scratch/$USER/tmp/phrs/endfix.XXXX); trap 'rm -rf "$W"' EXIT
log () { echo "[$(date -Is)] $*" >&2; }
case $V in v11) F=v11 ;; v131) F=v131 ;; *) echo "ERROR version $V"; exit 1 ;; esac
mkdir $O
log "start on $(hostname), version $V, J9R $J9R, J9C $J9C, CUT22 $CUT22, work $W, out $O"
R11=norm_$V/PAN011; C11=g1/final_${F}f/PAN011/fix1.pol/norm/PAN011; R27=norm_$V/PAN027; C27=g1/final_${F}d/PAN027/norm/PAN027
len () { awk -F'\t' -v c="$2" '$1 == c {print $2}' $1.fai; }
L9R=$(len $R11#2.fa.gz 'PAN011#2#chr9'); L9C=$(len $C11#2.fa.gz 'PAN011#2#chr9'); L22R=$(len $R27#1.fa.gz 'PAN027#1#chr22'); L22C=$(len $C27#1.fa.gz 'PAN027#1#chr22')
L9M=$(len $C27#2.fa.gz 'PAN027#2#chr9'); L9H1=$(len $R11#1.fa.gz 'PAN011#1#chr9')
log "lengths: released 9q $L9R, corrected 9q $L9C, released 22q $L22R, corrected 22q $L22C, PAN027 h2 chr9 $L9M, PAN011 h1 chr9 $L9H1"
[ "$L22C" = "$CUT22" ] || { log "ERROR corrected chr22 length $L22C != $CUT22"; exit 1; }
[ $((L9R - J9R)) -gt 100000 ] && [ $((L9C - J9C)) -gt 100000 ] || { log "ERROR junctions"; exit 1; }
R9W="PAN011#2#chr9:$((L9R - 299999))-$L9R"; C9W="PAN011#2#chr9:$((L9C - 299999))-$L9C"; H19W="PAN011#1#chr9:$((L9H1 - 299999))-$L9H1"
P1A='PAN011#1#chr1:1-300000'; P1B='PAN011#2#chr1:1-300000'; R22W="PAN027#1#chr22:$((L22R - 39999))-$L22R"; C22W="PAN027#1#chr22:$((L22C - 39999))-$L22C"
M9W="PAN027#2#chr9:$((L9M - 299999))-$L9M"
# junction check: the 2 kb before the junction are the same in released and corrected
[ "$($S faidx $R11#2.fa.gz PAN011#2#chr9:$((J9R - 1999))-$J9R | tail -n +2 | tr -d '\n')" = "$($S faidx $C11#2.fa.gz PAN011#2#chr9:$((J9C - 1999))-$J9C | tail -n +2 | tr -d '\n')" ] || { log "ERROR 2 kb before the 9q junction differ"; exit 1; }
[ "$($S faidx $R27#1.fa.gz PAN027#1#chr22:$((CUT22 - 1999))-$CUT22 | tail -n +2 | tr -d '\n')" = "$($S faidx $C27#1.fa.gz PAN027#1#chr22:$((CUT22 - 1999))-$CUT22 | tail -n +2 | tr -d '\n')" ] || { log "ERROR 2 kb before the 22q cut differ"; exit 1; }
log "junction checks passed"
{ $S faidx $R11#2.fa.gz $R9W | sed '1s/.*/>rel_PAN011_h2_chr9q/'; $S faidx $C11#2.fa.gz $C9W | sed '1s/.*/>cor_PAN011_h2_chr9q/'
  $S faidx $R11#1.fa.gz $P1A | sed '1s/.*/>rel_PAN011_h1_chr1p/'; $S faidx $C27#2.fa.gz $M9W | sed '1s/.*/>PAN027_h2_chr9q/'
  $S faidx $R27#1.fa.gz $R22W | sed '1s/.*/>rel_PAN027_h1_chr22q/'; $S faidx $C27#1.fa.gz $C22W | sed '1s/.*/>cor_PAN027_h1_chr22q/'; } > $O/seqs.fa
$S faidx $O/seqs.fa; cat $O/seqs.fa.fai >&2
printf "version\tL9R\tJ9R\tL9C\tJ9C\tL22R\tCUT22\n%s\t%s\t%s\t%s\t%s\t%s\t%s\n" $V $L9R $J9R $L9C $J9C $L22R $CUT22 > $O/coords.tsv
# released alignments in the windows
cramref () { local f=${1##*/} v p; [[ $f =~ \.(v11|v131)\.cram$ ]]; v=${BASH_REMATCH[1]}; p=$(echo $f | cut -d. -f2); echo $D/cram_refs/norm_$v.$p.fa.gz; }
HB11=$(ls hifi/bam/SRR*.PAN011.$V.bam); OC11=$(ls ont_full/SRR*.PAN011.$V.cram); HB27=$(ls hifi/bam/SRR*.PAN027.$V.bam); OC27=$(ls ont_full/SRR*.PAN027.$V.cram)
log "PAN011 HiFi: $HB11"; log "PAN011 ONT: $OC11"; log "PAN027 HiFi: $HB27"; log "PAN027 ONT: $OC27"
HEADER=1 $SR header < /dev/null > $O/reads_released.tsv
for b in $HB11; do $S view $b $R9W $H19W $P1A $P1B | $SR hifi_PAN011; done >> $O/reads_released.tsv
for b in $OC11; do $S view -T $(cramref $b) $b $R9W $H19W $P1A $P1B | $SR ont_PAN011; done >> $O/reads_released.tsv
for b in $HB27; do $S view $b $R22W | $SR hifi_PAN027; done >> $O/reads_released.tsv
for b in $OC27; do $S view -T $(cramref $b) $b $R22W | $SR ont_PAN027; done >> $O/reads_released.tsv
log "released records: $(tail -n +2 $O/reads_released.tsv | cut -f1 | sort | uniq -c | tr '\n' ' ')"
# chr22q read ends past the anchor
A=$((L22R - 30000)); HEADER=1 $TE $A header < /dev/null > $O/chr22q_tip_read_ends.tsv
for b in $HB27; do $S view -F 0x904 $b "PAN027#1#chr22:$A-$A" | $TE $A hifi; done >> $O/chr22q_tip_read_ends.tsv
for b in $OC27; do $S view -F 0x904 -T $(cramref $b) $b "PAN027#1#chr22:$A-$A" | $TE $A ont; done >> $O/chr22q_tip_read_ends.tsv
log "chr22q tip reads (anchor $A): $(tail -n +2 $O/chr22q_tip_read_ends.tsv | cut -f1 | sort | uniq -c | tr '\n' ' ')"
# chr22q bins: TTAGGG % and merqury error k-mers (k-mer start positions), last 30 kb of the released contig, 500 bp bins
$S faidx $R27#1.fa.gz "PAN027#1#chr22:$((L22R - 29999))-$L22R" | tail -n +2 | tr -d '\n' | tr a-z A-Z > $W/t22.txt
python3 - $W/t22.txt merqury/$V/PAN027/PAN027_hap1_only.bed.gz merqury/g1${F}d/PAN027/PAN027_hap1_only.bed.gz $L22R $CUT22 > $O/chr22q_bins.tsv <<'EOF'
import gzip, sys
s = open(sys.argv[1]).read(); L, K = int(sys.argv[4]), int(sys.argv[5]); W, N = 500, 60
if len(s) != W * N: sys.exit(f"ERROR sequence {len(s)} bp")
def km(p):
    v = [0] * N
    for l in gzip.open(p, "rt"):
        x = l.split("\t")
        if x[0] == "PAN027#1#chr22":
            i = (L - 1 - int(x[1])) // W
            if 0 <= i < N: v[i] += 1
    return v
ko, kf = km(sys.argv[2]), km(sys.argv[3])
print("bin_from_original_end\tbin_start_bp_from_end\tTTAGGG_pct\tmerqury_kmers_original\tmerqury_kmers_corrected\tremoved_by_trim")
for i in range(N):
    b = s[len(s) - (i + 1) * W:len(s) - i * W]
    print(f"{i}\t{i * W}\t{b.count('TTAGGG') * 6 * 100 / W:.1f}\t{ko[i]}\t{kf[i]}\t{int((i + 1) * W <= L - K)}")
print(f"chr22q bins: merqury k-mers in the last {W * N} bp {sum(ko)} -> {sum(kf)}", file=sys.stderr)
EOF
# candidates for the corrected 9q
{ $S faidx $C11#2.fa.gz "PAN011#2#chr9:$((J9C + 1))-$L9C" | sed '1s/.*/>cor_tail/'; } > $W/tails.fa
zcat $R11#1.fa.gz $R11#2.fa.gz > $W/rel.fa; zcat $C11#1.fa.gz $C11#2.fa.gz > $W/cor.fa
$MM -cx asm20 --eqx -N 50 -t $T $W/rel.fa $W/tails.fa > $W/tails.paf 2> $W/tails.log
awk -F'\t' '$11 >= 2000 {a = $8 - 10000; if (a < 0) a = 0; print $6 ":" a + 1 "-" $9 + 10000}' $W/tails.paf | sort -u > $W/hit_regions.txt
log "corrected-tail hit regions: $(wc -l < $W/hit_regions.txt)"; cat $W/hit_regions.txt >&2
REG="$R9W $H19W $P1A $P1B $(tr '\n' ' ' < $W/hit_regions.txt)"
dedup () { awk 'NR % 4 == 1 {k = !($1 in s); s[$1] = 1} k'; }
for b in $HB11; do $S view -b -F 0x900 $b $REG | $S fastq - 2> /dev/null; $S view -b -f 4 $b '*' | $S fastq - 2> /dev/null; done | dedup > $W/hifi.fq
for b in $OC11; do r=$(cramref $b); $S view -b -T $r -F 0x900 $b $REG | $S fastq - 2> /dev/null; $S view -b -T $r -f 4 $b '*' | $S fastq - 2> /dev/null; done | dedup > $W/ont.fq
for t in hifi ont; do log "$t candidates: $(awk 'NR % 4 == 1' $W/$t.fq | wc -l) reads, $(awk 'NR % 4 == 2 {s += length($0)} END {print s}' $W/$t.fq) bp"; done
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
python3 - $O $L9R <<'EOF'
import csv, sys
O, L = sys.argv[1], int(sys.argv[2])
def k(f, lab, c, lo): return {(r["read"], r["ref_start"], r["ref_end"], r["mapq"]) for r in csv.DictReader(open(f"{O}/{f}"), delimiter="\t")
                               if r["label"] == lab and r["contig"] == c and int(r["ref_start"]) >= lo and not int(r["flag"]) & 2304}
bad = 0
for t in ("hifi", "ont"):
    for c, lo in (("PAN011#2#chr9", L - 300000), ("PAN011#1#chr1", 0)):
        a, b = k("reads_released.tsv", f"{t}_PAN011", c, lo), k("reads_remap.tsv", f"{t}_PAN011_remap_rel", c, lo)
        print(f"CHECK {t} {c}: whole-genome {len(a)}, candidate remap {len(b)}, identical {len(a & b)}", file=sys.stderr); bad += a != b
if bad: sys.exit("ERROR candidate remap differs from the whole-genome alignments")
EOF
ls -la $O >&2; log "end"
