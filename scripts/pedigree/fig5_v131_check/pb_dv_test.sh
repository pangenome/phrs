#!/bin/bash
# Parabricks 4.7.1 deepvariant (GPU make_examples + call_variants, shortread mode, default model) on one contig of one all-to-one CRAM, compared with
# DeepVariant 1.10.0 (dv_short.sh output in illumina/dv_test) on the same contig: PASS calls by (pos, ref, alt, GT), and the hom-alt PASS calls
# (the candidate corrections) separately; wall time of each.
# usage: bash pb_dv_test.sh SM H SRC CONTIG GPU CORES   (lambda01). out: illumina/dv_test/SM#H.SRC.CONTIG.pb.{vcf,g.vcf}, .pb_vs_dv110.tsv
set -euxo pipefail
SM=$1; H=$2; SRC=$3; CT=$4; G=$5; C=$6; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; O=illumina/dv_test; T=$SM#$H.$SRC.$CT
R=illumina/ref/$SM#$H.decoy.fa; B=illumina/cram/$SM#$H.$SRC.cram; DV=$O/$T.vcf.gz; SIF=containers/parabricks_4.7.1-1.sif
log () { echo "[$(date -Is)] $*"; }; for f in $R $B $DV $SIF; do [ -s $f ] || { echo "ERROR missing $f"; exit 1; }; done
[ -e $O/$T.pb.g.vcf ] && { echo "ERROR $O/$T.pb.g.vcf exists"; exit 1; }
[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i $G) -ge 40000 ] || { echo "ERROR GPU $G has < 40,000 MiB free"; exit 1; }
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/pbdv.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
# Parabricks stops on the empty last line of the reference ("does not contain chromosome decoy#EBV_AJ507799.2"): a copy without empty lines,
# same names and sequences (lengths checked against the original .fai)
awk 'NF' $R > $W/ref.fa; /gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools faidx $W/ref.fa
cmp <(cut -f1,2 $R.fai) <(cut -f1,2 $W/ref.fa.fai) || { echo "ERROR the reference copy differs in names or lengths"; exit 1; }
log "reference copy without empty lines: $(grep -c . $W/ref.fa.fai) sequences, names and lengths equal to $R.fai"
awk -v c="$CT" -F'\t' '$1 == c {print $1 "\t0\t" $2}' $R.fai > $W/region.bed; [ $(wc -l < $W/region.bed) = 1 ] || { echo "ERROR contig $CT not in $R.fai"; exit 1; }
log "start Parabricks deepvariant $T on GPU $G, cores $C, region $(cat $W/region.bed | tr '\t' ' ')"
s=$(date +%s)
CUDA_VISIBLE_DEVICES=$G taskset -c $C apptainer exec --nv -B /moosefs,/scratch $SIF pbrun deepvariant --ref $W/ref.fa --in-bam $D/$B \
  --interval-file $W/region.bed --out-variants $W/$T.pb.g.vcf --gvcf --num-gpus 1 --tmp-dir $W
log "Parabricks wall $(( $(date +%s) - s )) s"; ls -la $W
cp $W/$T.pb.vcf $O/$T.pb.vcf; cp $W/$T.pb.g.vcf $O/$T.pb.g.vcf
python3 - $DV $O/$T.pb.vcf $O/$T.pb_vs_dv110.tsv <<'PY'
import gzip, sys
def load(p):
    o = gzip.open if p.endswith(".gz") else open; a = {}
    for l in o(p, "rt"):
        if l[0] == "#": continue
        x = l.rstrip("\n").split("\t")
        if x[6] != "PASS": continue
        gt = x[9].split(":")[0].replace("|", "/")
        for i, alt in enumerate(x[4].split(",")):
            if str(i + 1) in gt.split("/"): a[(x[0], int(x[1]), x[3], alt)] = gt
    return a
dv, pb = load(sys.argv[1]), load(sys.argv[2])
hom = lambda a: {k for k, g in a.items() if g == "1/1"}
rows = [("PASS alleles", dv.keys(), pb.keys()), ("hom-alt PASS (candidate corrections)", hom(dv), hom(pb))]
with open(sys.argv[3], "w") as f:
    f.write("set\tDV_1.10\tParabricks\tboth\tonly_DV\tonly_PB\tsame_GT_among_both\n")
    for n, a, b in rows:
        a, b = set(a), set(b); both = a & b; sg = sum(dv[k] == pb[k] for k in both)
        f.write(f"{n}\t{len(a)}\t{len(b)}\t{len(both)}\t{len(a - b)}\t{len(b - a)}\t{sg}\n")
print(open(sys.argv[3]).read(), file=sys.stderr)
PY
log "DONE $T"
