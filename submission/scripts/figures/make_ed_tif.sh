#!/bin/bash
# Extended Data figures as 300 dpi LZW TIFF for Nature (one file per figure).
# Every ED figure but the pedigree: the PDF that paper.tex includes, rasterized. Pedigree (ED6, label fig:ed6): the figure body of paper.tex (overpic panels A-C and the
# match-type key) typeset alone at the paper's text width, then rasterized, so the TIFF matches the PDF of the paper.
# Pedigree at 770 dpi: its 4.69 in width then keeps the 3,600 px of panel C (ED6C_paternal_corrected.png).
# usage (from submission/): bash scripts/figures/make_ed_tif.sh
set -euxo pipefail
cd "$(dirname "$0")/../.."
OUT=fig/ExtendedDataFigures/tif; DPI=300; TW=338.58778pt   # \textwidth of jnl.cls [pdflatex,mathphys]
mkdir -p $OUT
echo "$(date '+%F %T') start, dpi $DPI, out $OUT"
grep -o 'fig/ExtendedDataFigures/ED_Fig[0-9]*_[A-Za-z0-9_]*\.pdf' paper.tex | while read -r f; do
  n=$(pdfinfo "$f" | awk '/^Pages:/{print $2}'); [ "$n" = 1 ] || { echo "ERROR $f has $n pages"; exit 1; }
  b=$(basename "$f" .pdf); pdftoppm -r $DPI -tiff -tiffcompression lzw -singlefile "$f" $OUT/$b
  echo "$(date '+%F %T') $f -> $OUT/$b.tif $(identify -format '%wx%h px %x' $OUT/$b.tif) $(du -h $OUT/$b.tif | cut -f1)"
done
# ED6: lines from the \begin{figure} before \label{fig:ed6} up to the line before its \caption
L=$(grep -n 'label{fig:ed6}' paper.tex | cut -d: -f1); [ -n "$L" ]
S=$(head -n "$L" paper.tex | grep -n 'begin{figure}' | tail -1 | cut -d: -f1)
C=$(sed -n "${S},${L}p" paper.tex | grep -n '\\caption' | head -1 | cut -d: -f1); C=$((S + C - 2))
echo "ED6 body: paper.tex lines $((S + 1))-$C"
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
{ printf '\\documentclass[varwidth=%s,border=4pt]{standalone}\n\\usepackage[HTML]{xcolor}\\usepackage{graphicx}\\usepackage{overpic}\n\\begin{document}\\centering\n' $TW
  sed -n "$((S + 1)),${C}p" paper.tex; printf '\\end{document}\n'; } > $T/ed6.tex
cat $T/ed6.tex
TEXINPUTS=.:$T: pdflatex -interaction=nonstopmode -halt-on-error -output-directory $T $T/ed6.tex > $T/ed6.out || { cat $T/ed6.out; exit 1; }
pdftoppm -r 770 -tiff -tiffcompression lzw -singlefile $T/ed6.pdf $OUT/ED_Fig6_pedigree
echo "$(date '+%F %T') ED6 -> $OUT/ED_Fig6_pedigree.tif $(identify -format '%wx%h px %x' $OUT/ED_Fig6_pedigree.tif) $(du -h $OUT/ED_Fig6_pedigree.tif | cut -f1)"
echo "$(date '+%F %T') done, $(ls $OUT/*.tif | wc -l) TIFF files"
