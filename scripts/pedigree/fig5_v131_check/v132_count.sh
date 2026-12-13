#!/bin/bash
# Plan step 6 count: candidate errors left in v1.3.2 (short reads realigned to v1.3.2 + Parabricks DeepVariant), same filters as on v1.3.1:
# short_concord.py (Illumina cell + Element cell shared hom-alt PASS; GQ>=20; DP) and blood_check.py (blood Illumina, IG/TR/HLA mask
# lifted from v1.3.1 to v1.3.2 with v132_work/full/HAP.chain). Then a v1.3.1 vs v1.3.2 table of both summaries.
# usage: bash v132_count.sh CORES   (lambda01; waits for logs/v132.pbdv.SM.H.SRC.log DONE; out illumina_v132/concord/, v132_work/count.tsv)
set -euxo pipefail
C=$1; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; O=illumina_v132/concord; mkdir -p $O illumina_v132/immune
log () { echo "[$(date -Is)] $*"; }
for HP in PAN010#1 PAN010#2 PAN011#1 PAN011#2 PAN027#1 PAN027#2 PAN028#1 PAN028#2; do
  SM=${HP%#*}; H=${HP#*#}; V=illumina_v132/dv/$HP
  for src in illumina_cell element_cell illumina_blood; do until grep -q -E "^\[.*\] DONE $HP.$src.pb$" logs/v132.pbdv.$SM.$H.$src.log 2>/dev/null; do log "waiting for $HP $src"; sleep 300; done; done
  python3 - $HP <<'PY'
import sys
H = sys.argv[1]; B = {}; c = None
for x in open(f"v132_work/full/{H}.chain"):
    x = x.split()
    if not x: continue
    if x[0] == "chain": c = x[2]; t, q = int(x[5]), int(x[10]); B[c] = []; continue
    n = int(x[0]); B[c].append((t, t + n, q))
    if len(x) == 3: t += n + int(x[1]); q += n + int(x[2])
def lift(c, p):  # 0-based v1.3.1 -> v1.3.2; in a gap: start of the next block
    for a, b, q in B[c]:
        if p < b: return q + max(0, p - a)
    a, b, q = B[c][-1]; return q + b - a
with open(f"illumina_v132/immune/{H}.mask.bed", "w") as f:
    for l in open(f"illumina/immune/{H}.mask.bed"):
        x = l.rstrip("\n").split("\t"); f.write("\t".join([x[0], str(lift(x[0], int(x[1]))), str(lift(x[0], int(x[2])))] + x[3:]) + "\n")
PY
  log "start $HP (mask lifted: $(wc -l < illumina_v132/immune/$HP.mask.bed) intervals)"
  taskset -c $C python3 scripts_tmp/short_concord.py $V.illumina_cell.pb.vcf.gz $V.element_cell.pb.vcf.gz $O/$HP.cell
  taskset -c $C python3 scripts_tmp/blood_check.py $O/$HP.cell.tsv illumina_v132/immune/$HP.mask.bed $V.illumina_blood.pb.vcf.gz $V.illumina_blood.pb.g.vcf.gz $O/$HP.blood
  log "DONE $HP"
done
python3 - <<'PY' > v132_work/count.tsv
print("haplotype\tsummary\tlevel\tv131\tv132")
for s in ("PAN010", "PAN011", "PAN027", "PAN028"):
    for h in (1, 2):
        H = f"{s}#{h}"
        for k, col in (("cell", 1), ("blood", 2)):
            a = [l.rstrip("\n").split("\t") for l in open(f"illumina/concord/{H}.{k}.summary.tsv")][1:]
            b = [l.rstrip("\n").split("\t") for l in open(f"illumina_v132/concord/{H}.{k}.summary.tsv")][1:]
            for x, y in zip(a, b):
                assert x[0] == y[0]; print(f"{H}\t{k}\t{x[0]}\t{x[1]}\t{y[1]}" + ("" if k == "cell" else f"\thom_same {x[2]} -> {y[2]}"))
PY
cat v132_work/count.tsv; log "ALL DONE"
