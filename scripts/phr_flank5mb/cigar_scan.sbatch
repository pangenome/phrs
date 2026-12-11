#!/bin/bash
#SBATCH -p workers,highmem,1tbmem -c 16 --mem 16G -t 12:00:00 --exclude octopus05,octopus06,octopus07
# BUG (2026-12-08): keeps only the last cg:Z of a line, so it misses merged lines; use scripts/impg_check/paf_integrity.sbatch.
# Scan every PAF that job 2973090 loaded (sat5mb/paf_F001 and sat5mb/paf_rev_F001) for cg:Z CIGAR
# operations outside [0-9=XIDM] and for lines without 12 columns or without cg:Z.
# Output scan.tsv: file, records, records with other ops, lines without cg:Z, first record with other ops, first line without cg:Z.
# Usage: sbatch -o OUT/cigscan.%j.log cigar_scan.sbatch OUT
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/sat5mb; O=${1:?out dir}
echo "$(date) start on $(hostname)"
find $D/paf_F001 $D/paf_rev_F001 -maxdepth 1 -name "*.paf.gz" | sort > $O/files.txt
echo "files $(wc -l < $O/files.txt)"
cat > $O/scan.awk <<'AWK'
{ n++; c = ""
  for (i = 13; i <= NF; i++) if ($i ~ /^cg:Z:/) c = substr($i, 6)
  if (NF < 12 || c == "") { m++; if (!fm) fm = NR ":" substr($0, 1, 200); next }
  g = c; gsub(/[0-9=XIDM]/, "", g)
  if (g != "") { b++; if (!fb) fb = NR ":" $1 ":" $3 "-" $4 ":" $6 ":" $8 "-" $9 ":ops=" substr(g, 1, 10) } }
END { printf "%s\t%d\t%d\t%d\t%s\t%s\n", f, n, b, m, fb, fm }
AWK
xargs -P 16 -I{} bash -c "set -eo pipefail; zcat {} | awk -F'\t' -v f={} -f $O/scan.awk" < $O/files.txt > $O/scan.tsv
echo "$(date) done: files $(wc -l < $O/scan.tsv)"
awk -F'\t' '{r += $2; b += $3; m += $4; if ($3 > 0) fb++; if ($4 > 0) fm++} END {print "records", r, "with other ops", b, "in files", fb + 0, "lines without cg:Z", m, "in files", fm + 0}' $O/scan.tsv
