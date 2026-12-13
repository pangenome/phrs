#!/bin/bash
# Release folder of the WashU pedigree v1.3.2 (user 2026-12-10), same layout as release_v1.3.1-patch1, from the converged run:
#   assemblies/SAMPLE#H.fa.gz (+.fai, .gzi; bgzip of v132_work/round4/SAMPLE#H.fa, content checked by md5), manifest.tsv,
#   original_contig_lengths.tsv (copy of patch1's), vcf/ and chain/ (v132_work/release_vcf: v1.3.1 -> v1.3.2), changes/ (v132_work/ledger),
#   tables/assembly_summary.tsv (contigs, bp, N per haplotype for v1.3.1, patch1, v1.3.2), tables/qv.tsv (Merqury v1.3.1, patch1, v1.3.2), tables/qv_by_read_source.tsv (qv_sources.py),
#   for_collaborators/ (VCF and chain on the contig names of the downloaded v1.3.1 files; bcftools consensus of the downloaded file with
#   it must give the M5 of the package assembly contig by contig, as collab_vcf.sbatch did for patch1).
# usage: make_v132_package.sh CORES   (lambda01, run in washu_v131; README.md and for_collaborators/MESSAGE.md are written by hand)
set -euxo pipefail
C=$1; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; P=release_v1.3.2; P1=release_v1.3.1-patch1
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; B=/gnu/store/2vhd0r98x47gy8fcn4dnq7vq9ybnmm4w-bcftools-1.21/bin/bcftools
BG=/gnu/store/0p13ydr7lj09jvcc7z159nyhpv1mly6g-htslib-1.14/bin/bgzip; log(){ echo "[$(date -Is)] $*"; }
[ -e $P ] && [ "${STEP:-all}" = all ] && { echo "ERROR $P exists"; exit 1; }  # STEP=collab: VCF and chain copies + for_collaborators only
W=$(mktemp -d /scratch/$USER/tmp/phrs/v132pkg.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
mkdir -p $P/{assemblies,vcf,chain,changes,tables,for_collaborators}; log "start, out $D/$P, scratch $W, cores $C"
if [ "${STEP:-all}" = all ]; then
cp $P1/original_contig_lengths.tsv $P/
cp v132_work/ledger/v132.tsv $P/changes/changes.tsv; cp v132_work/ledger/v132.summary.tsv $P/changes/changes.summary.tsv
cp v132_work/ledger/v132.structural.tsv $P/changes/changes.structural.tsv
printf "version\tsample\thaplotype\tpath\tbytes\tcontigs\tbp\tmd5\n" > $P/manifest.tsv
printf "sample\thaplotype\tversion\tcontigs\tbp\tN_bases\n" > $P/tables/assembly_summary.tsv
for SM in PAN010 PAN011 PAN027 PAN028; do for h in 1 2; do H=$SM#$h; F=v132_work/round4/$H.fa; A=$P/assemblies/$H.fa.gz
  taskset -c $C $BG -@ 16 -i -c $F > $A; $S faidx $A
  [ "$(zcat $A | md5sum | cut -d' ' -f1)" = "$(md5sum < $F | cut -d' ' -f1)" ] || { echo "ERROR $A content differs from $F"; exit 1; }
  cmp <(cut -f1,2 $A.fai) <(cut -f1,2 $F.fai)
  printf "v1.3.2\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" $SM $h assemblies/$H.fa.gz $(stat -c %s $A) $(wc -l < $A.fai) $(awk '{s += $2} END {print s}' $A.fai) $(md5sum < $A | cut -d' ' -f1) >> $P/manifest.tsv
  for v in v1.3.1:v132_work/short/$H.v131.own.fa v1.3.1-patch1:$P1/assemblies/$H.fa.gz v1.3.2:$F; do
    zcat -f ${v#*:} | python3 -c "import sys; n = b = c = 0
for l in sys.stdin.buffer:
    if l[:1] == b'>': c += 1; continue
    l = l.rstrip(); b += len(l); n += l.count(b'N') + l.count(b'n')
print(f'$SM\t$h\t${v%%:*}\t{c}\t{b}\t{n}')" >> $P/tables/assembly_summary.tsv; done
  log "$H: assembly and summary done"
done; done
python3 - $P <<'PY'
import sys
P = sys.argv[1]; V = {"v1.3.1": "merqury/v131/{s}/{s}.qv", "v1.3.1-patch1": "p1/merqury/p1/{s}/{s}.qv", "v1.3.2": "merqury/v132r4/{s}/{s}.qv"}
with open(f"{P}/tables/qv.tsv", "w") as f:
    f.write("sample\thaplotype\tversion\terror_kmers\tQV\n")
    for s in ("PAN010", "PAN011", "PAN027", "PAN028"):
        for v, p in V.items():
            for l in open(p.format(s=s)):
                x = l.rstrip("\n").split("\t"); h = "both" if x[0] == "Both" else x[0].split("_hap")[1]
                f.write(f"{s}\t{h}\t{v}\t{x[1]}\t{x[3]}\n")
PY
python3 scripts_tmp/qv_sources.py $P/tables/qv_by_read_source.tsv
fi
for SM in PAN010 PAN011 PAN027 PAN028; do for h in 1 2; do H=$SM#$h
  cp v132_work/release_vcf/$H.v1.3.1_to_v1.3.2.vcf.gz $P/vcf/$SM.hap$h.v1.3.1_to_v1.3.2.vcf.gz
  cp v132_work/release_vcf/$H.v1.3.1_to_v1.3.2.vcf.gz.csi $P/vcf/$SM.hap$h.v1.3.1_to_v1.3.2.vcf.gz.csi
  cp v132_work/release_vcf/$H.v1.3.1_to_v1.3.2.chain $P/chain/$SM.hap$h.v1.3.1_to_v1.3.2.chain
done; done; log "vcf and chain copied"
O=$P/for_collaborators; printf "file\tmd5\n" > $O/input_md5.tsv; printf "file\tcontig\tlength\tM5\n" > $O/v132_M5.tsv
for SM in PAN010 PAN011 PAN027 PAN028; do for h in 1 2; do
  RAW=assemblies/${SM}_hap$h.v1.3.1.raw.fa.gz; N=norm_v131/$SM#$h.fa.gz; F=$P/assemblies/$SM#$h.fa.gz; V=$P/vcf/$SM.hap$h.v1.3.1_to_v1.3.2.vcf.gz; X=$O/${SM}_hap$h.v1.3.1_to_v1.3.2
  paste <(cut -f1,2 $N.fai) <(cut -f1,2 $RAW.fai) | awk -F'\t' '$2 != $4 {print "ERROR length " $0 > "/dev/stderr"; exit 1} {print $1 "\t" $3}' > $W/map.tsv
  $B annotate --rename-chrs $W/map.tsv -Oz -o $X.vcf.gz $V; $B index $X.vcf.gz
  [ "$($B view -H $V | wc -l)" = "$($B view -H $X.vcf.gz | wc -l)" ] || { echo "ERROR record count"; exit 1; }
  $B consensus -f $RAW -c $X.chain $X.vcf.gz > $W/out.fa 2> $W/cons.log; cat $W/cons.log
  $S dict $W/out.fa | awk -F'\t' '$1 == "@SQ" {print substr($2, 4) "\t" substr($3, 4) "\t" substr($4, 4)}' > $W/out.m5
  $S dict $F | awk -F'\t' '$1 == "@SQ" {print substr($2, 4) "\t" substr($3, 4) "\t" substr($4, 4)}' > $W/fin.m5
  paste <(cut -f2,3 $W/out.m5) <(cut -f2,3 $W/fin.m5) | awk -F'\t' '$1 != $3 || $2 != $4 {bad++} END {print "M5 or length mismatches: " bad + 0; exit bad > 0}'
  awk -v f="${SM}_hap$h.v1.3.2 (from $(basename $X).vcf.gz)" 'BEGIN {OFS = "\t"} {print f, $1, $2, $3}' $W/out.m5 >> $O/v132_M5.tsv
  printf "%s\t%s\n" ${SM}_hap$h.polished.v1.3.1.fasta $(zcat $RAW | md5sum | cut -d' ' -f1) >> $O/input_md5.tsv
  log "$SM hap$h: $($B view -H $X.vcf.gz | wc -l) records, consensus of the downloaded file == v1.3.2 in all contigs"
done; done
cat $P/manifest.tsv $P/tables/assembly_summary.tsv; find $P -type f | sort; log "DONE"
