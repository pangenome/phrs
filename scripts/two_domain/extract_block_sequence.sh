#!/usr/bin/env bash
# Extract the f7501 candidate sequence out of the PHR pangenome graph.
#
# Input: the low-copy core node table from f7501_sharing.py
#        (<prefix>.core_nodes.tsv, from graph_block_sharing.py output), and the
#        graph itself (GFA/GFAz, or an .og graph).
#
# Output (in --outdir):
#   f7501.nodes.txt        one node id per line, for odgi extract -l
#   f7501.graph.og         odgi graph (only when a GFA was given)
#   f7501.sub.og           subgraph induced by those nodes
#   f7501.sub.unchop.og    same, unchoped (maximal non-branching units = real block lengths)
#   f7501.sub.unchop.fa    all fragments of the subgraph
#   f7501.copies.fa        longest contiguous fragment per chromosome arm
#   f7501.copies.tsv       arm, fragment, bp, source path
#   f7501.longest.fa       ONE query sequence: the preferred arm, else the longest copy
#
# Then, for the primate single-copy test, search f7501.longest.fa against the
# diploid ape T2T assemblies with FastGA through sweepGA:
#
#   sweepga f7501.longest.fa mPanTro3.hap1.fa -o panTro3.paf --fastga \
#       --num-mappings many:many -f 512 -t 48
#
# (FastGA, not wfmash: the roadmap requires per-species identity floors and no
# upstream mapping cap; see README.md, primate section.)
#
# Usage:
#   scripts/two_domain/extract_block_sequence.sh \
#       --graph /moosefs/guarracino/HPRCv2/PHR_III/pggb_clean28/pggb/x.og \
#       --core-nodes /moosefs/.../two_domain_block.f7501.core_nodes.tsv \
#       --outdir /moosefs/.../f7501 --prefer chr3_q
set -euo pipefail

GRAPH=""
CORE=""
OUTDIR="f7501"
PREFER=""
MINLEN=5000
ODGI="${ODGI:-odgi}"

while [ $# -gt 0 ]; do
  case "$1" in
    --graph) GRAPH="$2"; shift 2 ;;
    --core-nodes) CORE="$2"; shift 2 ;;
    --outdir) OUTDIR="$2"; shift 2 ;;
    --prefer) PREFER="$2"; shift 2 ;;
    --min-len) MINLEN="$2"; shift 2 ;;
    -h|--help) sed -n '2,33p' "$0"; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 1 ;;
  esac
done

[ -n "$GRAPH" ] || { echo "need --graph" >&2; exit 1; }
[ -n "$CORE" ] || { echo "need --core-nodes" >&2; exit 1; }
command -v "$ODGI" >/dev/null || { echo "odgi not found (set ODGI=/path/to/odgi)" >&2; exit 1; }
mkdir -p "$OUTDIR"

# ---- 1. node list ------------------------------------------------------------
# core_nodes.tsv column 1 is the node id (header line dropped)
cut -f1 "$CORE" | tail -n +2 | grep -E '^[0-9]+$' | sort -n -u > "$OUTDIR/f7501.nodes.txt"
NODES=$(wc -l < "$OUTDIR/f7501.nodes.txt")
[ "$NODES" -gt 0 ] || { echo "no numeric node ids in $CORE" >&2; exit 1; }
echo "[1/5] $NODES nodes -> $OUTDIR/f7501.nodes.txt"

# ---- 2. graph to .og ---------------------------------------------------------
OG="$OUTDIR/f7501.graph.og"
case "$GRAPH" in
  *.og) OG="$GRAPH"; echo "[2/5] using odgi graph $OG" ;;
  *)    echo "[2/5] odgi build"; "$ODGI" build -g "$GRAPH" -o "$OG" ;;
esac

# ---- 3. extract + unchop -----------------------------------------------------
echo "[3/5] odgi extract -l"
"$ODGI" extract -i "$OG" -l "$OUTDIR/f7501.nodes.txt" -o "$OUTDIR/f7501.sub.og"
echo "[4/5] odgi unchop"
"$ODGI" unchop -i "$OUTDIR/f7501.sub.og" -o "$OUTDIR/f7501.sub.unchop.og"
"$ODGI" paths -i "$OUTDIR/f7501.sub.unchop.og" -f > "$OUTDIR/f7501.sub.unchop.fa"

# ---- 4. longest contiguous fragment per arm ---------------------------------
# odgi paths -f writes unwrapped FASTA (one header, one sequence line per record).
# Fragment headers are  path:start-end  (0-based, end exclusive).
echo "[5/5] longest fragment per arm (min $MINLEN bp)"
paste - - < "$OUTDIR/f7501.sub.unchop.fa" \
| awk -F'\t' -v minlen="$MINLEN" '
  {
    hdr = $1; sub(/^>/, "", hdr)
    seq = $2
    n = split(hdr, a, ":")
    base = a[1]; for (i = 2; i < n; i++) base = base ":" a[i]
    arm = base
    if (match(base, /(chr[0-9A-Za-z]+)_(parm|qarm|p|q)$/)) {
      arm = substr(base, RSTART, RLENGTH)
      sub(/_parm$/, "_p", arm); sub(/_qarm$/, "_q", arm)
    }
    len = length(seq)
    if (len < minlen) next
    if (len > best[arm]) { best[arm] = len; bestname[arm] = hdr; bestpath[arm] = base }
  }
  END { for (b in best) printf "%s\t%s\t%d\t%s\n", b, bestname[b], best[b], bestpath[b] }' \
| sort -t$'\t' -k3,3nr > "$OUTDIR/f7501.copies.tsv"

[ -s "$OUTDIR/f7501.copies.tsv" ] || { echo "no fragment >= $MINLEN bp; lower --min-len" >&2; exit 1; }

awk -F'\t' '{ print $2 }' "$OUTDIR/f7501.copies.tsv" > "$OUTDIR/.wanted_names"
paste - - < "$OUTDIR/f7501.sub.unchop.fa" \
| awk -F'\t' -v list="$OUTDIR/.wanted_names" '
  BEGIN { while ((getline l < list) > 0) want[l] = 1; close(list) }
  { hdr = $1; sub(/^>/, "", hdr); if (hdr in want) { print ">" hdr; print $2 } }' \
> "$OUTDIR/f7501.copies.fa"
rm -f "$OUTDIR/.wanted_names"

# ---- 5. single query: preferred arm, else longest copy ----------------------
PICK=""
if [ -n "$PREFER" ]; then
  PICK=$(awk -F'\t' -v p="$PREFER" '$1 == p { print $2; exit }' "$OUTDIR/f7501.copies.tsv")
  if [ -z "$PICK" ]; then
    PICK=$(awk -F'\t' -v p="$PREFER" 'index($2, p) == 1 { print $2; exit }' "$OUTDIR/f7501.copies.tsv")
  fi
  [ -n "$PICK" ] || echo "warning: --prefer $PREFER not found, using the longest copy" >&2
fi
[ -n "$PICK" ] || PICK=$(head -1 "$OUTDIR/f7501.copies.tsv" | cut -f2)

awk -v n="$PICK" 'BEGIN { RS = ">" } NR > 1 { split($0, L, "\n"); if (L[1] == n) { print ">" L[1]; print L[2] } }' \
  "$OUTDIR/f7501.copies.fa" > "$OUTDIR/f7501.longest.fa"
[ -s "$OUTDIR/f7501.longest.fa" ] || { echo "failed to write the query sequence" >&2; exit 1; }
cp "$OUTDIR/f7501.longest.fa" "$OUTDIR/query.fa"

echo
echo "copies (arm, fragment, bp):"
cut -f1-3 "$OUTDIR/f7501.copies.tsv" | column -t
echo
echo "query   : $OUTDIR/f7501.longest.fa  ($PICK)"
echo "length  : $(awk 'NR==2{print length($0)}' "$OUTDIR/f7501.longest.fa") bp"
echo "arms    : $(wc -l < "$OUTDIR/f7501.copies.tsv")"
echo
echo "next: FastGA search against the ape T2T assemblies (README.md, primate section)"
