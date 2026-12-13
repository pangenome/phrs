#!/bin/bash
# IG, TR and HLA loci on each haplotype of the all-to-one short-read references, placed two ways: 20 kb CHM13 anchors just outside each
# locus, and the locus genes themselves (minimap2 -x asm5, primary alignments). Mask = from the inner end of the left anchor to the inner
# end of the right anchor on the same chromosome (a locus whose right anchor runs past the CHM13 chromosome end, IGH, is masked from the left
# anchor to the contig end); per locus and haplotype the log and loci_check.tsv give both placements.
# usage: bash immune_mask.sh THREADS CORES   (lambda01). out: illumina/immune/{loci,anchors,genes}.bed, SM#H.mask.bed, loci_check.tsv
set -euxo pipefail
T=$1; C=$2; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; O=illumina/immune; mkdir -p $O
MM=/gnu/store/7xpn4bkg6jknk3mzdk0alkrxz5i40j8c-minimap2-2.24/bin/minimap2; S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
REF=/moosefs/guarracino/HPRCv2/dipc_t2t/ref/chm13v2.fa;  # CHM13 v2.0, contigs named 1..22, X, Y (chr1 248,387,328 bp)
 log () { echo "[$(date -Is)] $*"; }
python3 scripts_tmp/immune_loci.py scripts_tmp/chm13v2.0_RefSeq_Liftoff_v5.2.gff3.gz $O
for b in anchors genes; do awk '{sub(/^chr/, "", $1); print $1":"$2+1"-"$3}' $O/$b.bed | $S faidx -r - $REF > $O/$b.raw.fa
  paste <(grep '^>' $O/$b.raw.fa) <(cut -f4 $O/$b.bed) | awk '{print $2}' > $O/$b.names; awk -v f=$O/$b.names 'BEGIN{while((getline n < f) > 0) N[++i]=n} /^>/{print ">" N[++j]; next} {print}' $O/$b.raw.fa > $O/$b.fa
  [ $(grep -c '^>' $O/$b.fa) = $(wc -l < $O/$b.bed) ] || { echo "ERROR $b: FASTA records differ from BED rows"; exit 1; }; log "$b: $(grep -c '^>' $O/$b.fa) sequences"; done
echo -e "haplotype\tlocus\tchm13_bp\tanchor_L\tanchor_R\tmask_start\tmask_end\tmask_bp\tgenes\tgenes_primary_same_chr\tgenes_inside_mask" > $O/loci_check.tsv
for SM in PAN010 PAN011 PAN027 PAN028; do for H in 1 2; do
  R=illumina/ref/$SM#$H.decoy.fa; log "start $SM#$H"
  taskset -c $C $MM -t $T -x asm5 --secondary=no -c $R $O/anchors.fa > $O/$SM#$H.anchors.paf 2> $O/$SM#$H.anchors.mm.log
  taskset -c $C $MM -t $T -x asm5 --secondary=no -c $R $O/genes.fa > $O/$SM#$H.genes.paf 2> $O/$SM#$H.genes.mm.log
  python3 - $SM#$H $O $REF.fai $R.fai <<'PY' >> $O/loci_check.tsv
import collections, sys
hp, O, CF, HF = sys.argv[1:5]; loci = [l.split() for l in open(f"{O}/loci.bed")]; bad = 0
CL = {'chr' + l.split()[0]: int(l.split()[1]) for l in open(CF)}; HL = {l.split()[0]: int(l.split()[1]) for l in open(HF)}
def best(p):  # per query: primary alignment with the most matching bases
    b = {}
    for l in open(p):
        x = l.split("\t")
        if "tp:A:P" not in l: continue
        if x[0] not in b or int(x[9]) > int(b[x[0]][9]): b[x[0]] = x
    return b
an, ge = best(f"{O}/{hp}.anchors.paf"), best(f"{O}/{hp}.genes.paf"); mask = open(f"{O}/{hp}.mask.bed", "w")
for c, s, e, n in loci:
    ctg = f"{hp}#{c}"; L, R = an.get(n + "_L"), an.get(n + "_R")
    ok = lambda a: a is not None and a[5] == ctg and int(a[9]) >= 0.9 * int(a[1])
    gs = [v for k, v in ge.items() if k.split("|")[0] == n]; same = [v for v in gs if v[5] == ctg]
    toend = int(e) + 20_000 > CL[c]
    if ok(L) and (ok(R) or toend):
        # inner ends: the anchor end next to the locus (forward strand: L query end, R query start)
        lo = int(L[8]) if L[4] == "+" else int(L[7]); hi = HL[ctg] if toend else (int(R[7]) if R[4] == "+" else int(R[8])); ms, me = min(lo, hi), max(lo, hi)
        ins = sum(ms <= int(v[7]) and int(v[8]) <= me for v in same); mask.write(f"{ctg}\t{ms}\t{me}\t{n}\n")
        print(f"{hp}\t{n}\t{int(e) - int(s)}\t{L[4]}{L[5]}:{L[7]}-{L[8]}\t{'contig_end' if toend else R[4] + R[5] + ':' + R[7] + '-' + R[8]}\t{ms}\t{me}\t{me - ms}\t{len(gs)}\t{len(same)}\t{ins}")
    else:
        print(f"{hp}\t{n}\t{int(e) - int(s)}\t{L[5] + ':' + L[7] + '-' + L[8] if L else 'none'}\t{R[5] + ':' + R[7] + '-' + R[8] if R else 'none'}\tNA\tNA\tNA\t{len(gs)}\t{len(same)}\tNA")
        print(f"ERROR {hp} {n}: an anchor did not place on {ctg} with >= 90% of its length", file=sys.stderr); bad += 1
sys.exit(1 if bad else 0)
PY
  log "done $SM#$H: $(wc -l < $O/$SM#$H.mask.bed) loci masked"; done; done
column -t $O/loci_check.tsv; log "DONE"
