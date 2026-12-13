#!/bin/bash
# Are the reads of a query FASTQ the same molecules as reads of a whole SRA run? (e.g. ccs vs DeepConsensus of the same SMRT cells)
# Key = bases 51-90 of each query read and the reverse complement of bases -90..-51; one pass over the run: a run read matches a query
# read when one of its two keys equals a query key and its length is within 5% of the query read. Different molecules share a 40-mer
# key mostly inside repeats, so the match fraction of a same-cell pair is near 1 and of a different-cell pair near 0.
# usage: bash same_molecule_prefix.sh QUERY_FQ RUN_SRA OUT_TSV
set -euxo pipefail
F=/gnu/store/sjzg68akxlirqmm9vmmhrfvxnvdx7fa7-sra-tools-2.10.6/bin/fastq-dump; echo "[$(date -Is)] start $1 vs $2"
$F -Z $2 2> /dev/null | awk -v Q=$1 -v O=$3 '
function rc(s,  r, i) { r = ""; for (i = length(s); i > 0; i--) r = r c[substr(s, i, 1)]; return r }
BEGIN { c["A"] = "T"; c["C"] = "G"; c["G"] = "C"; c["T"] = "A"; c["N"] = "N"
  while ((getline l < Q) > 0) { n++; if (n % 4 == 2 && length(l) >= 200) { q++; L[q] = length(l); k1[substr(l, 51, 40)] = k1[substr(l, 51, 40)] " " q; k2[rc(substr(l, length(l) - 89, 40))] = k2[rc(substr(l, length(l) - 89, 40))] " " q } } }
NR % 4 == 2 { a = substr($0, 51, 40); b = rc(substr($0, length($0) - 89, 40)); s = ""
  if (a in k1) s = s k1[a]; if (b in k2) s = s k2[b]
  if (s == "") { # the run read may be in the other orientation
    a2 = rc(substr($0, length($0) - 89, 40)); b2 = substr($0, 51, 40); if (a2 in k1) s = s k1[a2] }
  if (s != "") { m = split(s, x, " "); for (i = 1; i <= m; i++) if (x[i] != "" && (length($0) - L[x[i]])^2 <= (0.05 * L[x[i]])^2) hit[x[i]] = 1 } }
END { for (i in hit) h++; printf "query_reads\tmatched\tfraction\trun_reads\n%d\t%d\t%.3f\t%d\n", q, h, h / q, NR / 4 > O }'
cat $3; echo "[$(date -Is)] DONE"
