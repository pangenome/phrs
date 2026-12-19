#!/bin/bash
# Extended Data Tables as LZW TIFF for Nature (one image per table: title and table body, no caption text).
# Each table is cut from paper.tex at run time, never from a copy: the tables after \section*{Extended Data Tables}, in
# order, so the first one is ED_Table1.tif and the second ED_Table2.tif. From a table float we take (1) the bold first
# sentence of its \caption (the title), and (2) the body, the lines after \label{tab:...} up to \end{tabular} (it
# includes \small and \resizebox{\linewidth}{!}{...} where the table has them). The notes under the tabular and the rest
# of the caption go in the figure legends file, not in the image. The body is typeset alone in a standalone document
# at the paper's text width (so \resizebox scales it as in paper.tex) with the packages that jnl.cls loads for tables
# (graphicx, multirow, amsmath, amssymb, amsfonts, booktabs, xcolor, textcomp) plus siunitx as paper.tex, then rasterized at 600 dpi.
# usage (from anywhere): bash submission/scripts/figures/make_ed_tables_tif.sh
# Working files stay in /tmp/ed_tables_work (overwritten at each run) so a failed run can be debugged.
set -euxo pipefail
cd "$(dirname "$0")/../.."
OUT=fig/ExtendedDataFigures/tif; DPI=600; TW=338.58778pt   # \textwidth of jnl.cls [pdflatex,mathphys]
W=/tmp/ed_tables_work
log () { echo "$(date '+%F %T %Z') $*"; }
mkdir -p $OUT $W
log "start: paper.tex $(wc -l < paper.tex) lines, md5 $(md5sum paper.tex | cut -d' ' -f1), dpi $DPI, text width $TW, out $OUT, work $W"
S=$(grep -n '\\section\*{Extended Data Tables}' paper.tex | cut -d: -f1)
[ -n "$S" ] || { echo "ERROR no \\section*{Extended Data Tables} in paper.tex"; exit 1; }
LABELS=$(grep -n '\\label{tab:' paper.tex | awk -F: -v s="$S" '$1 > s {print $1}')
[ -n "$LABELS" ] || { echo "ERROR no table label after line $S"; exit 1; }
log "Extended Data Tables section at paper.tex line $S, table labels at lines: $(echo $LABELS)"
N=0
for L in $LABELS; do
  N=$((N + 1))
  LAB=$(sed -n "${L}p" paper.tex | sed 's/.*\\label{\([^}]*\)}.*/\1/')
  B=$(head -n "$L" paper.tex | grep -n '\\begin{table}' | tail -1 | cut -d: -f1)       # float start
  E=$(tail -n +"$L" paper.tex | grep -n '\\end{table}' | head -1 | cut -d: -f1); E=$((L + E - 1))   # float end
  [ -n "$B" ] && [ "$E" -gt "$L" ] || { echo "ERROR cannot find the float of $LAB (label line $L)"; exit 1; }
  # title: the \textbf{...} that opens the \caption (no nested braces in the titles), newlines to spaces
  TITLE=$(sed -n "${B},${L}p" paper.tex | perl -0777 -ne 'print $1 if /\\caption\{\\textbf\{([^{}]*)\}/' | tr '\n' ' ' | sed 's/  */ /g; s/ *$//')
  [ -n "$TITLE" ] || { echo "ERROR no \\caption{\\textbf{...}} title in $LAB (lines $B-$L)"; exit 1; }
  # body: after the label up to the first \end{tabular} (that line included)
  sed -n "$((L + 1)),${E}p" paper.tex | awk '{print} /\\end\{tabular\}/ {found = 1; exit} END {exit !found}' > $W/ed_table$N.body.tex \
    || { echo "ERROR no \\end{tabular} after $LAB"; exit 1; }
  NB=$(grep -c '\\begin{tabular}' $W/ed_table$N.body.tex); NE=$(grep -c '\\end{tabular}' $W/ed_table$N.body.tex)
  [ "$NB" = 1 ] && [ "$NE" = 1 ] || { echo "ERROR $LAB body has $NB begin and $NE end tabular"; exit 1; }
  log "ED table $N: label $LAB, float paper.tex lines $B-$E, body $(wc -l < $W/ed_table$N.body.tex) lines, title: $TITLE"
  {
    printf '\\documentclass[varwidth=%s,border=10pt]{standalone}\n' "$TW"
    printf '\\usepackage{graphicx}\\usepackage{multirow}\\usepackage{amsmath,amssymb,amsfonts}\\usepackage{booktabs}\\usepackage{xcolor}\\usepackage{textcomp}\\usepackage{siunitx}\n'
    printf '\\begin{document}\\centering\n'
    printf '{\\small\\textbf{Extended Data Table %s $|$ %s}}\\par\\medskip\n' "$N" "$TITLE"
    cat $W/ed_table$N.body.tex
    printf '\\end{document}\n'
  } > $W/ed_table$N.tex
  cat $W/ed_table$N.tex
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory $W $W/ed_table$N.tex > $W/ed_table$N.out || { cat $W/ed_table$N.out; exit 1; }
  P=$(pdfinfo $W/ed_table$N.pdf | awk '/^Pages:/ {print $2}'); [ "$P" = 1 ] || { echo "ERROR ed_table$N.pdf has $P pages"; exit 1; }
  log "ed_table$N.pdf: $(pdfinfo $W/ed_table$N.pdf | awk '/^Page size:/ {print $3, "x", $5, "pt"}'), fonts: $(pdffonts $W/ed_table$N.pdf | awk 'NR > 2 {print $1}' | tr '\n' ' ')"
  pdftoppm -r $DPI -tiff -tiffcompression lzw -singlefile $W/ed_table$N.pdf $OUT/ED_Table$N
  log "$OUT/ED_Table$N.tif $(identify -format '%wx%h px, %x x %y %U, %[compression]' $OUT/ED_Table$N.tif), $(du -h $OUT/ED_Table$N.tif | cut -f1)"
done
log "done, $N tables, $(ls $OUT/ED_Table*.tif | wc -l) ED_Table TIFF files in $OUT"
