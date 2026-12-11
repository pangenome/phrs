#!/bin/bash
#SBATCH -p workers,tux -c 16 --mem 16G -t 1-00:00:00 --exclude octopus02,octopus05,octopus06,octopus07
# Integrity scan of wfmash PAFs (replaces cigar_scan.sbatch, which kept only the last cg:Z of a line and so missed
# lines where a truncated record runs into the next one). Per file: records (lines), lines without exactly 17 fields,
# lines without exactly one cg:Z, (with SPAN=1) lines whose CIGAR (=,X,I,D,M only) does not span the record's query and target
# coordinates, and whether the file ends without a newline (gawk RT), first bad line. A wfmash part truncated mid-record (node /scratch full,
# wfmash exits 0) shows up as a line with two cg:Z fields at the part boundary.
# The CIGAR span check costs about 150 s per 116 MB PAF, so it runs only with SPAN=1 in the environment; a merged
# line always has more than 17 fields, which the default scan reports.
# Usage: sbatch -o OUT/paf_integrity.%j.log [--export=ALL,SPAN=1] paf_integrity.sbatch OUT DIR [DIR ...]
set -euxo pipefail
O=${1:?out dir}; shift; SPAN=${SPAN:-0}; echo "span check: $SPAN"
GAWK=/gnu/store/15pibsa0j48dafnamhv0g9b12xml7brj-gawk-5.3.0/bin/gawk; $GAWK --version | head -1  # tux nodes have only mawk
echo "$(date) start on $(hostname), dirs: $*"
find -L "$@" -maxdepth 1 -name "*.paf.gz" | sort > $O/integrity.files.txt
echo "files $(wc -l < $O/integrity.files.txt)"
cat > $O/integrity.awk <<'AWK'
{ n++; k = 0; c = ""
  for (i = 13; i <= NF; i++) if ($i ~ /^cg:Z:/) { k++; c = substr($i, 6) }
  if (NF != 17) nf++
  if (k != 1) nc++
  if ((NF != 17 || k != 1) && !first) first = NR ":nf=" NF ":ncg=" k ":" $1 ":" $3 "-" $4
  if (SPAN && k == 1) { q = 0; t = 0; bad = 0; m = split(c, num, /[=XIDM]/, op)
    for (j = 1; j < m; j++) { if (num[j] !~ /^[0-9]+$/) bad = 1; if (op[j] != "D") q += num[j]; if (op[j] != "I") t += num[j] }
    if (bad || num[m] != "" || q != $4 - $3 || t != $9 - $8) { sp++; if (!first) first = NR ":span:" $1 ":" $3 "-" $4 ":q" q ":t" t } } }
END { printf "%s\t%d\t%d\t%d\t%d\t%d\t%s\n", f, n, nf, nc, sp, (n > 0 && RT == ""), first }
AWK
export GAWK; xargs -P 16 -I{} bash -c "set -eo pipefail; zcat {} | $GAWK -F'\t' -v f={} -v SPAN=$SPAN -f $O/integrity.awk" < $O/integrity.files.txt > $O/integrity.tsv
echo "$(date) done: files $(wc -l < $O/integrity.tsv)"
$GAWK -F'\t' '{split($1, a, "/"); d = a[length(a) - 1]; r[d] += $2; nf[d] += $3; nc[d] += $4; sp[d] += $5; nn[d] += $6; if ($3 + $4 + $5 + $6 > 0) fb[d]++; nfile[d]++}
  END {for (d in r) print d, "files", nfile[d], "records", r[d], "lines_not_17_fields", nf[d], "lines_not_one_cg", nc[d], "span_mismatch", sp[d], "no_final_newline", nn[d], "files_with_problems", fb[d] + 0}' $O/integrity.tsv
