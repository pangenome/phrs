#!/bin/bash
# Differences between the released and the corrected tail of one contig (WFA2 global), and HiFi allele counts at each difference.
# usage: bash end_diff_check.sh SM HAP CONTIG REL_START FINAL_DIR FINAL_START OUT_DIR   (1-based starts; to the contig ends; run on octopus01)
set -euxo pipefail
SM=$1; H=$2; C=$3; RS=$4; FD=$5; FS=$6; O=$7
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
[ -e $O ] && { echo "ERROR $O exists"; exit 1; }; mkdir -p $O
RL=$(awk -v c=$C '$1 == c {print $2}' norm_v131/$SM#$H.fa.gz.fai); FL=$(awk -v c=$C '$1 == c {print $2}' $FD/$SM#$H.fa.gz.fai)
$S faidx norm_v131/$SM#$H.fa.gz "$C:$RS-$RL" > $O/released.fa; $S faidx $FD/$SM#$H.fa.gz "$C:$FS-$FL" > $O/final.fa
scripts_tmp/wfa2-49c255d/wfa2_global $O/final.fa $O/released.fa > $O/aln.txt
python3 - $O $RS $FS <<'PY' > $O/diffs.tsv
import re, sys
o, RS, FS = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
sc, cig = open(f"{o}/aln.txt").read().split()
t = "".join(open(f"{o}/released.fa").read().split("\n")[1:]); q = "".join(open(f"{o}/final.fa").read().split("\n")[1:])
ti = qi = 0; print("op\tlength\treleased_pos\tfinal_pos\treleased_seq\tfinal_seq\treleased_context\tfinal_context")
for k, op in re.findall(r"(\d+)([=XID])", cig):
    k = int(k)
    if op != "=":
        a, b = t[ti:ti + (k if op != "I" else 0)], q[qi:qi + (k if op != "D" else 0)]
        print(f"{op}\t{k}\t{RS + ti}\t{FS + qi}\t{a[:60] or '-'}\t{b[:60] or '-'}\t{t[max(0, ti - 15):ti + 15]}\t{q[max(0, qi - 15):qi + 15]}")
    if op in "=X": ti += k; qi += k
    elif op == "I": qi += k
    else: ti += k
print(f"# score {sc}", file=sys.stderr)
PY
echo "differences: $(($(wc -l < $O/diffs.tsv) - 1))"; cat $O/diffs.tsv | cut -c1-300
