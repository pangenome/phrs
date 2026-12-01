#!/bin/bash
# alignments of other flanks onto the 61-bp array of a target Xp flank: per 5 kb window of the array, number of aligned query flanks (X / Y),
# and the array length of the aligned X/Y partners vs those not aligned
set -euo pipefail
f=$1; T=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/test_mashcomm
p=/moosefs/guarracino/HPRCv2/PHR_III/all-vs-all.1Mb.p95/hprcv2.1Mb.telo_500kb_trimmed.all-vs-$(echo "$f" | tr ':@#-' '____').paf.gz
read s e len < <(awk -F'\t' -v f="$f" '$1 == f {print $2 * 1000, $3 * 1000, $4}' $T/xp.array61.tsv)
echo "$f array $s-$e ($len kb)"
zcat $p | awk -F'\t' -v s=$s -v e=$e 'NR == FNR {a[$1] = $4; next} $8 < e && $9 > s && $1 ~ /_chr[XY]_parm/ {for (w = int(s / 5000); w * 5000 < e; w++) if ($8 < w * 5000 + 5000 && $9 > w * 5000 && ($9 < w*5000+5000 ? $9 : w*5000+5000) - ($8 > w*5000 ? $8 : w*5000) >= 3000 && !((w, $1) in seen)) {seen[w, $1] = 1; c[w]++}; al[$1] = 1}
  END {for (w = int(s / 5000); w * 5000 < e; w++) printf "window %d kb: %d partner flanks with >= 3 kb\n", w * 5, c[w] + 0
       m = 0; k = 0; for (q in al) if (q in a) {m += a[q]; k++}; printf "aligned partners %d, mean array %.1f kb\n", k, (k ? m / k : 0)}' $T/xp.array61.tsv -
