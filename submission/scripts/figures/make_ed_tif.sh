#!/bin/bash
# Extended Data figures as LZW TIFF for Nature (one file per figure, at least 300 dpi at print size).
# The figures are drawn at print size (fig_style.R / fig_style.py), so each dpi below is chosen to keep at least the pixel
# width of the former TIFF (ED2 and ED8 4,500 px, ED5 2,160 px, ED3 4,363 px).
# Every ED figure but ED1, ED3, ED4, ED6 and ED7: the PDF that paper.tex includes, rasterized. Pedigree (ED7, label fig:ed7): the figure body of paper.tex (overpic panels A-C and the
# match-type key) typeset alone at the paper's text width, then rasterized, so the TIFF matches the PDF of the paper.
# Pedigree at 770 dpi: its 4.69 in width then keeps the 3,600 px of panel C (ED7C_paternal_corrected.png).
# usage (from submission/): bash scripts/figures/make_ed_tif.sh
set -euxo pipefail
cd "$(dirname "$0")/../.."
OUT=fig/ExtendedDataFigures/tif; DPI=300; TW=338.58778pt   # \textwidth of jnl.cls [pdflatex,mathphys]
mkdir -p $OUT
echo "$(date '+%F %T') start, dpi $DPI, out $OUT"
grep -o 'fig/ExtendedDataFigures/ED_Fig[0-9]*_[A-Za-z0-9_]*\.pdf' paper.tex | grep -v -e ED_Fig3_ -e ED_Fig4_ -e ED_Fig6_ | while read -r f; do
  n=$(pdfinfo "$f" | awk '/^Pages:/{print $2}'); [ "$n" = 1 ] || { echo "ERROR $f has $n pages"; exit 1; }
  b=$(basename "$f" .pdf)
  case $b in ED_Fig2_*|ED_Fig8_*) r=960;; ED_Fig5_*) r=483;; *) r=$DPI;; esac   # 338 and 322 pt wide PDFs
  pdftoppm -r $r -tiff -tiffcompression lzw -singlefile "$f" $OUT/$b
  echo "$(date '+%F %T') $f -> $OUT/$b.tif $(identify -format '%wx%h px %x' $OUT/$b.tif) $(du -h $OUT/$b.tif | cut -f1)"
done
# ED3, ED4, ED6 (panel letters set by \put in paper.tex), ED7 and ED1 (figures assembled in paper.tex from several panels): lines from the \begin{figure} before \label{fig:edN}
# up to the line before its \caption, typeset alone at the paper's text width with a 14 pt white border (4 pt cut the ED4 panel letters, which sit above the image), then rasterized.
# ED3 at 955 dpi (its print-size body is 329.8 pt wide, so it keeps 4,363 px), ED4 at 680 and ED6 at 822 dpi (3,444 and 4,163 px, at least their former 3,195 and 4,160 px), ED7 at 770 dpi (keeps the 3,600 px of panel C), ED1 at 444 dpi (keeps the 1,793 px of its browser panels at 0.86 text width, 291.2 pt).
# The standalone preamble has no font package, as paper.tex, so \sffamily panel letters are Computer Modern Sans in both.
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
body () {  # LABEL DPI NAME
  L=$(grep -n "label{fig:$1}" paper.tex | cut -d: -f1); [ -n "$L" ]
  S=$(head -n "$L" paper.tex | grep -n 'begin{figure}' | tail -1 | cut -d: -f1)
  C=$(sed -n "${S},${L}p" paper.tex | grep -n '\\caption' | head -1 | cut -d: -f1); C=$((S + C - 2))
  echo "$1 body: paper.tex lines $((S + 1))-$C"
  { printf '\\documentclass[varwidth=%s,border=14pt]{standalone}\n\\usepackage[HTML]{xcolor}\\usepackage{graphicx}\\usepackage{overpic}\n\\begin{document}\\centering\n' $TW
    sed -n "$((S + 1)),${C}p" paper.tex; printf '\\end{document}\n'; } > $T/$1.tex
  cat $T/$1.tex
  TEXINPUTS=.:$T: pdflatex -interaction=nonstopmode -halt-on-error -output-directory $T $T/$1.tex > $T/$1.out || { cat $T/$1.out; exit 1; }
  pdftoppm -r $2 -tiff -tiffcompression lzw -singlefile $T/$1.pdf $OUT/$3
  echo "$(date '+%F %T') $1 -> $OUT/$3.tif $(identify -format '%wx%h px %x' $OUT/$3.tif) $(du -h $OUT/$3.tif | cut -f1)"
}
body ed3 955 ED_Fig3_mapping_quality
body ed4 680 ED_Fig4_paralog_allelic_scope
body ed6 822 ED_Fig6_telomere_profile
body ed7 770 ED_Fig7_pedigree
body ed1 444 ED_Fig1_browser_views
echo "$(date '+%F %T') done, $(ls $OUT/*.tif | wc -l) TIFF files"
