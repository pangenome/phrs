#!/bin/bash
# Lost wfmash parts in flank5mb_wfmash_split.sbatch logs (runs before the per-part check of 2026-12-08). A part lost to a
# full node /scratch leaves no merged line when it is cut at a line end or is empty, so paf_integrity.sbatch misses it;
# its GNU time file is then empty too, so the log line "part i: N records;" has no timing. Also prints logs where the
# well-formed wfmash "Found N mapping records" lines sum above the records written (lines garbled by the 4 parallel
# parts are skipped, so the reverse case is not informative).
# Usage: bash lost_parts_check.sh LOG [LOG ...]
set -euo pipefail
echo "logs: $#"
echo "--- parts without timing (lost):"; grep -HE "^\[20[^]]*\] part [0-9]+: [0-9]+ records; *$" "$@" || echo none
echo "--- found > written:"
for l in "$@"; do awk -v l="$l" '/^\[wfmash::align\] Found [0-9]+ mapping records for alignment \([0-9]+ query bp, [0-9]+ target bp\)$/ {f += $3}
  /^\[20.*\] done: [0-9]+ records/ {for (i = 1; i <= NF; i++) if ($i == "done:") w = $(i + 1); d = 1} END {if (d && f > w) print l, f, w}' "$l"; done
