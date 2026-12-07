#!/bin/bash
# v1.3.1-patch1 (package of 2026-12-04, 108 differences put back) -> final reverts of rv2 and rv3 (2026-12-05, 110 put back): the two
# 1-base substitutions of change 142.g142 in PAN011 hap 1 chr16 (0-based 92,991,331 and 92,991,321 = VCF POS 92,991,332 and 92,991,322, FAMILY=released,
# put back to the released base) are removed from the VCF of PAN011 hap 1, in both VCF flavours (norm_v131 names SAMPLE#H#chrN, and the names of the
# released files SAMPLE.chrN.haplotypeH.maternal|paternal), and the chain is rebuilt. The assemblies of rv3 were deleted (cleanup 2026-12-05), so every step is checked:
#  1. each removed record is a single 1 bp substitution of 142.g142 with FAMILY=released (else ERROR), exactly 2 records;
#  2. the consensus of the OLD VCF has the M5 of all 23 contigs listed in IN/patch1_M5.tsv (the package as released);
#  3. old and new consensus differ in no contig but chr16, and there in exactly 2 bases, the new one = REF and the old one = ALT of the removed records.
# usage: bash patch1_rv3_vcf.sh IN_DIR OUT_DIR   (lambda01; IN_DIR: PAN011.hap1.vcf.gz, PAN011_hap1.v1.3.1_to_patch1.vcf.gz, patch1_M5.tsv)
set -euxo pipefail
IN=$1; OUT=$2; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; export REF_PATH=/nonexistent/%s
B=/gnu/store/z0030n89k5wdgz9s3lr54rwxnh9gqgzj-bcftools-1.21/bin/bcftools; S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
mkdir -p $OUT /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/rv3vcf.XXXX); log () { echo "[$(date -Is)] $*"; }; log "start, $($B --version | head -1)"
P1=92991322; P2=92991332
proc () {  # KIND VCF CONTIG REF OUTVCF OUTCHAIN
  local K=$1 V=$2 C=$3 R=$4 OV=$5 OC=$6; log "$K: $V contig $C ref $R"
  : > $W/$K.removed.tsv
  for p in $P1 $P2; do
    $B query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/CHANGE\t%INFO/FAMILY\n' -r $C:$p-$p $V > $W/$K.rec.$p
    [ $(wc -l < $W/$K.rec.$p) = 1 ] || { echo "ERROR $K: $(wc -l < $W/$K.rec.$p) records at $C:$p"; exit 1; }
    awk -F'\t' -v c=$C -v p=$p '$1 != c || $2 != p || length($3) != 1 || length($4) != 1 || $5 != "142.g142" || $6 != "released" {print "ERROR unexpected record " $0; exit 1}' $W/$K.rec.$p
    cat $W/$K.rec.$p >> $W/$K.removed.tsv
  done
  log "$K: removing $(wc -l < $W/$K.removed.tsv) records (contig pos ref alt change family; bases read from the public WashU assembly only to check the removal)"; cut -f1,2,5,6 $W/$K.removed.tsv
  local N0=$($B view -H $V | wc -l)
  $B view -e "CHROM==\"$C\" && (POS==$P1 || POS==$P2)" -Oz -o $OV $V; $B index -f $OV
  local N1=$($B view -H $OV | wc -l); [ $((N0 - N1)) = 2 ] || { echo "ERROR $K: $N0 -> $N1 records"; exit 1; }; log "$K: $N0 -> $N1 records"
  $B consensus -f $R -c $W/$K.old.chain $V > $W/$K.old.fa 2> $W/$K.old.log; cat $W/$K.old.log
  $B consensus -f $R -c $OC $OV > $W/$K.new.fa 2> $W/$K.new.log; cat $W/$K.new.log
  for t in old new; do $S dict $W/$K.$t.fa | awk -F'\t' '$1 == "@SQ" {print substr($2, 4) "\t" substr($3, 4) "\t" substr($4, 4)}' > $W/$K.$t.m5; done
  python3 - $K $W $IN/patch1_M5.tsv $C <<'PY'
import sys
K, W, M5, C = sys.argv[1:5]
rd = lambda p: [l.rstrip("\n").split("\t") for l in open(p)]
old, new = rd(f"{W}/{K}.old.m5"), rd(f"{W}/{K}.new.m5")
ref = [(c, n, m) for f, c, n, m in rd(M5)[1:] if f.startswith("PAN011_hap1")]
if not (len(old) == len(new) == len(ref) == 23): sys.exit(f"ERROR contig counts old {len(old)} new {len(new)} released table {len(ref)}")
bad = [o[0] for o, r in zip(old, ref) if o[1:] != list(r[1:])]  # same contig order; the table has the released names, the norm run the SAMPLE#H#chrN names
if bad: sys.exit(f"ERROR the consensus of the old VCF differs from the released patch1 M5 table in {bad}")
print(f"{K}: consensus of the old VCF == released patch1 M5 table in 23 of 23 contigs", file=sys.stderr)
diff = [o[0] for o, n in zip(old, new) if o != n]
print(f"{K}: contigs whose length or M5 changed: {diff}", file=sys.stderr)
if diff != [C]: sys.exit(f"ERROR changed contigs {diff}, expected [{C}]")
def seq(p, c):
    s = []; on = False
    for l in open(p):
        if l[0] == ">": on = l[1:].split()[0] == c; continue
        if on: s.append(l.strip())
    return "".join(s).upper()
a, b = seq(f"{W}/{K}.old.fa", C), seq(f"{W}/{K}.new.fa", C)
if len(a) != len(b): sys.exit("ERROR lengths differ")
step = 1 << 20; pos = []
for i in range(0, len(a), step):
    if a[i:i + step] != b[i:i + step]: pos += [j for j in range(i, min(i + step, len(a))) if a[j] != b[j]]
rem = [l.rstrip("\n").split("\t") for l in open(f"{W}/{K}.removed.tsv")]
if len(pos) != 2: sys.exit(f"ERROR {len(pos)} differing bases: {pos}")
got = sorted((a[i], b[i]) for i in pos); exp = sorted((r[3].upper(), r[2].upper()) for r in rem)
if got != exp: sys.exit(f"ERROR bases (old, new) {got} != removed (ALT, REF) {exp}")
print(f"{K}: {C} differs in exactly 2 bases (0-based patch1 positions {pos}), new = REF and old = ALT of the 2 removed records", file=sys.stderr)
PY
  cp $W/$K.new.m5 $OUT/$K.new.m5
}
mkdir -p $OUT/vcf $OUT/chain $OUT/for_collaborators
proc norm $IN/PAN011.hap1.vcf.gz PAN011#1#chr16 norm_v131/PAN011#1.fa.gz $OUT/vcf/PAN011.hap1.vcf.gz $OUT/chain/PAN011.hap1.v1.3.1_to_patch1.chain
proc collab $IN/PAN011_hap1.v1.3.1_to_patch1.vcf.gz PAN011.chr16.haplotype1.maternal assemblies/PAN011_hap1.v1.3.1.raw.fa.gz $OUT/for_collaborators/PAN011_hap1.v1.3.1_to_patch1.vcf.gz $OUT/for_collaborators/PAN011_hap1.v1.3.1_to_patch1.chain
log "DONE; M5 of the new consensus: $OUT/norm.new.m5 (norm names) and $OUT/collab.new.m5"; rm -r $W
