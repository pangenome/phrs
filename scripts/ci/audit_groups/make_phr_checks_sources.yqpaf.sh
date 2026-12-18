#!/bin/bash
# Runs on octopus01 (read only): ssh octopus01 bash -s < make_phr_checks_sources.yqpaf.sh
# For each of the 101 chrY q-arm flanks of the 5 Mb call, the wfmash records (F001 fixed) whose partner is a 5 Mb p-arm flank and whose
# Yq end lies 300 to 500 kb from the telomere, grouped by partner chromosome and by 5 kb bin of the Yq distance from the telomere.
# Output columns: yq_flank, partner_chr, bin_start_bp (Yq distance from the telomere), n_records, min_partner_start, max_partner_end (bp from the partner telomere)
set -euo pipefail
W=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/sat5mb/paf_rev_F001_fixed
LO=300000; HI=500000; BIN=5000
printf 'yq_flank\tpartner_chr\tbin_start_bp\tn_records\tmin_partner_start\tmax_partner_end\n'
for f in $(ls $W | grep 'chrY_qarm.paf.gz$'); do
  zcat $W/$f | awk -F'\t' -v lo=$LO -v hi=$HI -v bin=$BIN '
    { n = split($1, a, "_"); if (a[n] != "parm") next
      d = $7 - $9; if (d < lo || d >= hi) next
      b = int(d / bin) * bin; k = $6 "\t" a[n-1] "\t" b; c[k]++
      if (!(k in mn) || $3 < mn[k]) mn[k] = $3
      if ($4 > mx[k]) mx[k] = $4 }
    END { for (k in c) print k "\t" c[k] "\t" mn[k] "\t" mx[k] }'
done
