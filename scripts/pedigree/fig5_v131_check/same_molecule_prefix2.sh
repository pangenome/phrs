#!/bin/bash
# Stricter same-molecule test, per query read: a run read matches a query read when BOTH its start key (bases 51-90) and its end key
# (reverse complement of bases -90..-51) equal those of the query read (or of the query read reverse-complemented) and the lengths
# differ by <= 1%. Repeats rarely give both keys plus the length. Output: one row per query read: query index, query block (from the
# query FASTQ name "@RUN.N"), matched (0/1), index of the first matching run read (spot number, tells which part of the run).
# usage: bash same_molecule_prefix2.sh QUERY_FQ RUN_SRA OUT_TSV
set -euxo pipefail
F=/gnu/store/sjzg68akxlirqmm9vmmhrfvxnvdx7fa7-sra-tools-2.10.6/bin/fastq-dump; echo "[$(date -Is)] start $1 vs $2"
$F -Z $2 2> /dev/null | awk -v Q=$1 -v O=$3 '
function rc(s,  r, i) { r = ""; for (i = length(s); i > 0; i--) r = r c[substr(s, i, 1)]; return r }
BEGIN { c["A"] = "T"; c["C"] = "G"; c["G"] = "C"; c["T"] = "A"; c["N"] = "N"
  while ((getline l < Q) > 0) { n++; if (n % 4 == 1) { split(l, h, /[. ]/); nm = h[2] } if (n % 4 == 2 && length(l) >= 200) { q++; L[q] = length(l); S[q] = nm
    K[substr(l, 51, 40) ":" rc(substr(l, length(l) - 89, 40))] = q } } }
NR % 4 == 2 { a = substr($0, 51, 40); b = rc(substr($0, length($0) - 89, 40)); x = 0
  if ((a ":" b) in K) x = K[a ":" b]; else if ((b ":" a) in K) x = K[b ":" a]
  if (x && !(x in hit) && (length($0) - L[x])^2 <= (0.01 * L[x])^2) hit[x] = (NR + 2) / 4 }
END { print "query\tquery_spot\tmatched\trun_spot" > O; for (i = 1; i <= q; i++) { print i "\t" S[i] "\t" ((i in hit) ? 1 : 0) "\t" ((i in hit) ? hit[i] : "NA") > O; m += (i in hit) }
  printf "query_reads %d matched %d fraction %.3f run_reads %d\n", q, m, m / q, NR / 4 }'
echo "[$(date -Is)] DONE"
