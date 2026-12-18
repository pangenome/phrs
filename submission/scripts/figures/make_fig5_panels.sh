#!/usr/bin/env bash
# Generate the Fig5 ribbon panel(s) as separate cropped PDF+PNG,
# with NO baked-in panel letter and NO per-panel legend (letters + one shared
# legend are added in paper.tex). Panel A (pedigree) is made by make_fig5_pedigree.R.
# Needs: python3 (stdlib only) + inkscape. Reads vendored data/ inputs.
set -euxo pipefail
cd "$(git rev-parse --show-toplevel)"

PLOTTER=submission/scripts/figures/fig5_ribbon_plotter.py
OUT=${FIG5_PANELS_OUT:-submission/fig/MainFigures}; mkdir -p "$OUT"
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

# crop window (SVG user units): keep content y in [CROP_Y0, CROP_Y0+CROP_H]
# and trim empty left margin (content/row-labels start at x~186) to give the
# chromosomes more horizontal space when scaled to \linewidth.
# Colour ONLY the runs we claim: the obligate PAR1 control and the single exchange
# supported by the donor-heterozygosity test. Everything else (notably 1p/5q) is drawn
# gray, because the class-winner rule also colours thin-margin runs that are
# indistinguishable from standing polymorphism among the grandparents' haplotypes.
ONLY_CATEGORIES="PAR_XY,chr9_chr3_candidate"

CROP_Y0=75; CROP_H=565; CROP_X0=100; CROP_W=$((3600 - CROP_X0))  # 100, not 165: at 165 the middle row label is cut to "ELF.p"

gen () {  # id  query_label  h1_label  h2_label  out_base  [data_prefix (default fig5_)]
  local id="$1" q="$2" h1="$3" h2="$4" base="$5" dp="${6:-fig5_}"
  echo ">>> panel $base ($id)"
  FIG5_HIDE_LEGEND=1 python3 "$PLOTTER" \
    --comparison-id "$id" \
    --class-winners "data/${dp}${id}.class_winners.impg_similarity.tsv.gz" \
    --query-fai "data/${dp}${id}.query.fa.fai" \
    --target-fai "data/${dp}${id}.target.fa.fai" \
    --output-dir "$TMP" \
    --query-label "$q" --target-h1-label "$h1" --target-h2-label "$h2" \
    --only-categories "${ONLY_CATEGORIES:-}" \
    --panel-label ""
  local svg="$TMP/${id}.whole_genome_homologous_context_ribbon.svg"
  local cropped="$TMP/${base}.crop.svg"
  # The plotter draws on a 3600-unit canvas. Exported 1:1 that becomes a ~36 in page,
  # which then gets scaled to \linewidth in paper.tex (~5.5 in) and the labels become
  # unreadable (~2 pt). Dividing the SVG's width/height (not its viewBox) by RENDER_DIV
  # shrinks the page while leaving every coordinate and font size in user units, so the
  # text ends up RENDER_DIV times larger relative to the printed width.
  local RENDER_DIV=5
  # crop the viewBox/height to the content band
  python3 - "$svg" "$cropped" "$CROP_Y0" "$CROP_H" "$CROP_X0" "$CROP_W" "$RENDER_DIV" <<'PY'
import sys,re
svg,out,y0,h,x0,w,div=sys.argv[1:8]
y0,h,x0,w=int(y0),int(h),int(x0),int(w)
div=float(div)
s=open(svg).read()
s=re.sub(r'viewBox="0 0 3600 840"', f'viewBox="{x0} {y0} {w} {h}"', s, count=1)
s=re.sub(r'width="3600"',  f'width="{w/div:.1f}"',  s, count=1)
s=re.sub(r'height="840"',  f'height="{h/div:.1f}"', s, count=1)
# the "100%" background rect is anchored at (0,0); after shifting the viewBox it
# no longer covers the whole visible region -> replace with a full-crop white rect
s=s.replace('<rect width="100%" height="100%" fill="white"/>',
            f'<rect x="{x0}" y="{y0}" width="{w}" height="{h}" fill="white"/>', 1)
open(out,'w').write(s)
PY
  inkscape --export-type=pdf --export-filename="$OUT/${base}.pdf" "$cropped"
  inkscape --export-type=png -w 3600 --export-filename="$OUT/${base}.png" "$cropped"
}

gen PAN027pat_vs_PAN011_joint "PAN027 paternal (mother)" "PAN011 hap 1 (grandfather)" "PAN011 hap 2 (grandfather)" Fig5C_paternal   # retired panel, not in the paper (archived 2026-12-18 in archive/submission_fig_unused/)

# Retired with the label correction: the maternal (PAN027mat_vs_PAN010) and KID
# (PAN028mat_vs_PAN027) ribbon panels. The KID panel queried hap1, which is the
# paternal copy on chr1,3,5,9 - see RESPONSE_CHANGELOG.md.
# Extended Data Fig. 7C: the same comparison on the corrected v1.1 assemblies of all four individuals (G1 reassembly, father's
# chr9q end from his own HiFi reads, SELF.m chr22q tip trim), query in 2 Mb pieces, N=18 mapping filter
# (scripts/pedigree/fig5_v131_check: fig5_align_chunk.sbatch, fig5_similarity_s.sbatch; washu_v131/fig5_final/n18/pat).
# Only PAR1 is coloured: no chr9q/chr3q or chr1p/chr5q run remains.
# CROP_X0 0 (was 100; at 165 the middle row label was cut to "ELF.p"): the two-line labels PAN011 / hap N (grandfather) then clear
# the panel letter C that paper.tex puts at the top left
# FIG5_CALLOUT_AT: the PAR1 label sits in the free area above chr10-12 with a leader to the run (above PAR1 it overlapped the
# grey chrX ribbons, 2026-12-17)
# FIG5_PT_PER_UNIT: text in pt on the page (paper.tex includes the panel at the 338.59 pt text width over 3600 units): track labels on
# three lines at 6 pt, chromosome numbers at 5 pt (2026-12-18); CROP_Y0 0 and CROP_H 690 keep the raised numbers and the third label line
CROP_X0=0 CROP_W=3600 CROP_Y0=0 CROP_H=690 FIG5_PT_PER_UNIT=0.0940522 ONLY_CATEGORIES="PAR_XY" FIG5_CALLOUT_AT="2650,185,end" gen PAN027pat_vs_PAN011_joint "PAN027|paternal|(mother)" "PAN011|hap 1|(grandfather)" "PAN011|hap 2|(grandfather)" ED7C_paternal_corrected "${ED7C_PREFIX:-fig5_v132_}"
echo "done: $OUT/Fig5C_paternal.{pdf,png} $OUT/ED7C_paternal_corrected.{pdf,png}"
