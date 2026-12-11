#!/usr/bin/env bash
# Tracked-changes PDF of paper.tex against the submitted version (commit cc7921d), for the editor.
# usage (from submission/): bash make_tracked_changes.sh WORKDIR   -> writes paper_tracked_changes.pdf here
# latexdiff 1.4.0 from conda-forge: conda create -p ~/miniforge3/envs/latexdiff -c conda-forge latexdiff
# Deleted text that cites the removed Fig. 5 shows the number 5 instead of an undefined \ref.
set -euxo pipefail
W=$1; E=${LATEXDIFF_ENV:-$HOME/miniforge3/envs/latexdiff/bin}; HERE=$(pwd)
mkdir -p "$W"; cp -r . "$W"/
git show cc7921d:submission/paper.tex > "$W/old.tex"
cd "$W"
"$E/perl" "$E/latexdiff" --math-markup=coarse old.tex paper.tex > diff.tex
echo "removed-figure refs: $(grep -c 'ref{fig:fig5}' diff.tex)"
sed -i 's/\\ref{fig:fig5}/5/g' diff.tex
sed 's/paper/diff/g' compile.sh > compile_diff.sh
bash compile_diff.sh > build.log 2>&1
echo "undefined in final pass: $(awk '/undefined/{n++} END{print n+0}' diff.log)"
cp diff.pdf "$HERE/paper_tracked_changes.pdf"
