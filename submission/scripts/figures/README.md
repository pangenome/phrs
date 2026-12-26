# submission/scripts/figures: main-figure generators

Reproduces every manuscript figure. Most generators read inputs already in the repo (`data/`,
base R). The Fig. 4, ED4 and ED5 generators read two JSON files that are compressed in `data/audit_sources/homogenization/` (commands below), the ED6 generator reads `data/audit_sources/terra/telomere_profile_arms.tsv` (written by `scripts/ci/telomere_profile_arms.py`), and write `figure_*.{pdf,png}` next to the script, which we then copy to the file named in the table. Run from the repo root unless noted, then rebuild:
`( cd submission && make )`.

All figures share one style at print size, set in `fig_style.R` (R) and `fig_style.py` (Python): axis titles 7 pt, tick labels, legends and text 6 pt, dense labels 4-5 pt, horizontal tick labels. `( cd submission && bash scripts/figures/make_ed_tif.sh )` writes the Extended Data TIFFs, with a dpi per figure that keeps at least the former pixel width (values in its header). `( cd submission && bash scripts/figures/make_ed_tables_tif.sh )` writes the two Extended Data Tables as `ED_Table1.tif` and `ED_Table2.tif` (600 dpi, title and table body only), cut from `paper.tex` at run time. Each PDF is drawn at its size on the page and `paper.tex` includes it at scale 1 (`overpic [scale=1,abs,unit=1pt]` or a width equal to the PDF width), with panel letters placed in pt. Fig. 1a, Fig. 1b and Fig. 2b are drawn larger (their scripts multiply the font sizes by `PG`) and included at the text width, where their fonts have the same sizes.

## What is computed vs copied

Numbering below is the current paper (4 main figures, ED1-ED8, since 2026-12-10 when the pairwise-alignment figure and the
candidate panel of the pedigree figure were removed). File names and labels (`FigN*`, `ED_FigN*`, `ED1*`, `fig:figN`, `fig:edN`)
follow these numbers (renumbered on 2026-12-19 into the order of first citation in the text), except the three pedigree panels of ED7 (`MainFigures/Fig5A_pedigree.pdf`, `Fig5B_zoom9q3q.pdf`,
`ED7C_paternal_corrected.png`), whose names the pedigree pipeline (`scripts/pedigree/fig5_v131_check/p1/p1_paths.patch`) checks.
Every figure is computed by a script except ED1 (UCSC browser screenshots).

| Figure | Files | Generator |
|---|---|---|
| Fig. 1A | `Fig1a_genomewide.{pdf,png}` | `Rscript submission/scripts/figures/make_fig1a_genomewide.R` (reads `data/hprc25272-wf.CHM13.100kb-xm5-id098-l10000-o3000.tsv.gz`, legend bins [a, b) labeled 5-9, 10-14, 15+ since 2026-12-11) |
| Fig. 1B | `Fig1b_lengths.{pdf,png}` | `Rscript submission/scripts/figures/make_fig1b_lengths.R data/all-vs-all.1Mb.p95.id95.len.final33.tsv` (final set; without the argument the script reads the submitted set) |
| Fig. 2A | `Fig2a_pggb_layout.png` | `make_fig2a_pggb_layout.R` (here), final graph, 754-seed partition (command below) |
| Fig. 2B | `Fig2bc_jaccard.{pdf,png}` | `make_fig2bc_jaccard_heatmaps.R` (here), final-graph matrix, 754-seed partition |
| Fig. 3 | `Fig3_contacts.pdf` | `make_fig3_contacts.R` (here), on the tables that `submission/scripts/source_data/make_source_data_fig3.py` writes into `data/final33/fig3_contacts/` |
| Fig. 4 | `Fig4_concerted_evolution.pdf` | `paper_prep/figures/fig5_concerted/figure_fig5_concerted.py` |
| ED1 | `ED1{a,b,c}_C*.png` | **copied, not computed**: UCSC hs1 browser screenshots (`fix_fig3_sedef_label.py`, below) |
| ED2 | `ED_Fig2_copy_number_ontology_heatmap.pdf` | `scripts/community_rerun/ed2_partition.sh V7FINAL_DIR COMMUNITIES_TSV COMMUNITY_BLOCKS_TSV CHROM_SIZES OUT_DIR` (arguments described in its header; runs `make_functional_component_heatmap.R` with a partition) |
| ED3 | `ED_Fig3_mapping_quality.pdf` | `make_ed3_mapping_quality.R` (here), on `data/audit_sources/contact3d/mapq.txt` |
| ED4 | `ED_Fig4_paralog_allelic_scope.pdf` | `paper_prep/figures/ed5_paralog_allelic/figure_ed5_paralog_allelic.py` (`ED5_K15` for the partition) |
| ED5 | `ED_Fig5_duplicon_trees.pdf` | `scripts/cladistics/plot_duplicon_trees.py` (command below) |
| ED6 | `ED_Fig6_telomere_profile.pdf` | `paper_prep/figures/ed6_telomere_profile/figure_ed6_telomere_profile.py` |
| ED7 | `Fig5A_pedigree.pdf`, `Fig5B_zoom9q3q.pdf`, `ED7C_paternal_corrected.png` | `make_fig5_pedigree.R` (panel a), `make_fig5_zoom.R` (panel b, command below, on the class winners `data/fig5_rel131_*` and `data/fig5_v132_*` of the whole-chromosome 10:10 scan) and `bash submission/scripts/figures/make_fig5_panels.sh` (panel c, on the class winners `data/fig5_v132_*` and on `submission/supporting_material/Fig5_pedigree_runs.tsv`) |
| ED8 | `ED_Fig8_module_maps.pdf` | `paper_prep/figures/ed3_module_maps/figure_ed3_module_maps.R` (tables from `scripts/cladistics/arm_module_*.py`) |

`paper.tex` includes vectors (`.pdf`) for every computed panel except Fig. 2A and ED7C (`ED7C_paternal_corrected.png`)
(`.png`); Fig. 2B is a single combined `Fig2bc_jaccard.pdf`; the ED1 browser panels are `.png`.

## Computed scripts here (location-aware, run from anywhere)

```bash
Rscript submission/scripts/figures/make_fig1b_lengths.R data/all-vs-all.1Mb.p95.id95.len.final33.tsv   # Fig1b  final set;  PHR length heatstrip per arm (10 kbp length columns from 0 to 500+, p and q panels both left to right)
Rscript submission/scripts/figures/make_fig2a_pggb_layout.R --layout data/fig2a_pggb_layout.clean28.og.lay.tsv.gz --node-comm data/fig2a_node_community.clean28.tsv.gz --anchor-nodes data/fig2a_anchor_nodes.clean28.tsv --rotate 152   # Fig2a  graph without the 28 excluded ends (2026-11-28); without options it redraws the March graph
Rscript submission/scripts/figures/make_fig2a_pggb_layout.R --layout data/fig2a_pggb_layout.final33.og.lay.tsv.gz --node-comm data/fig2a_node_community.final33.freq754.tsv.gz --anchor-nodes data/fig2a_anchor_nodes.final33.tsv --rotate 332   # Fig2a  final graph (33 ends excluded), 754-seed partition (2026-12-09). Inputs: scripts/community_rerun/fig2a_inputs.sbatch steps; anchors from the clean28 nodes by scripts/community_rerun/fig2a_anchor_translate.sh, except PAR1: the CHM13 SHOX node lies in the separate PAR1 component, so we used the C15 node of the main component with most C15 nodes within 3 kb of layout distance (456657)
Rscript submission/scripts/figures/make_fig2bc_jaccard_heatmaps.R data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv paper_prep/figures/fig1/architecture_per_arm.tsv data/chm13.phrs.final.bed data/all-vs-all.1Mb.p95.id95.len.final33.tsv data/chm13.chrom.sizes   # Fig2bc on the final graph (33 ends excluded) with the 754-seed partition (2026-12-09); the clean28 inputs with data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv redraw the previous panel; without arguments it redraws the March matrix
python3 submission/scripts/source_data/make_source_data_fig3.py && Rscript submission/scripts/figures/make_fig3_contacts.R   # Fig. 3 and its Source Data
Rscript submission/scripts/figures/make_ed3_mapping_quality.R   # ED3
# inputs of Fig. 4, ED4 and ED5 in a temporary folder
D=$(mktemp -d); for f in hprc_het duplicon_monophyly_pangenome; do xz -dc data/audit_sources/homogenization/$f.json.xz > $D/$f.json; done; cp data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv $D/
(cd paper_prep/figures/fig5_concerted && FIG5_INPUT_DIR=$D python3 figure_fig5_concerted.py)   # Fig. 4, also writes submission/source_data/Source_Data_Fig4.xlsx
(cd paper_prep/figures/ed5_paralog_allelic && ED5_K15=$D/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv python3 figure_ed5_paralog_allelic.py --json $D/hprc_het.json)   # ED4
python3 scripts/cladistics/plot_duplicon_trees.py --json $D/duplicon_monophyly_pangenome.json scripts/cladistics/duplicon_monophyly.json:ACRO_P_REPEAT --out submission/fig/ExtendedDataFigures/ED_Fig5_duplicon_trees   # ED5
# ED7 panel b: released (v1.3.1) and corrected (v1.3.2) assemblies, drawn in v1.3.1 coordinates
W=PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz; FIG5_ZOOM_REL=data/fig5_rel131_$W FIG5_ZOOM_CORR=data/fig5_v132_$W FIG5_ZOOM_SHIFT=7731 FIG5_ZOOM_CORR_SHIFT=67 Rscript submission/scripts/figures/make_fig5_zoom.R
```

These resolve `data/` and `submission/fig/` from their own path (override with
`DATA_DIR=` / `OUT_DIR=`).

## Computed deck generators (migrated)

Fig1b and Fig2a were previously rendered by frozen slide generators under
`slides/v2-review-zoom/_revision_assets/` and copied in. Both are now built
directly by `make_fig1b_lengths.R` and `make_fig2a_pggb_layout.R` above (the
frozen slide assets are left untouched for provenance;
`submission/notes/20260521_pptx-slide-image-provenance.md`).

## Computed: Fig1a

`Rscript submission/scripts/figures/make_fig1a_genomewide.R` writes `submission/fig/MainFigures/Fig1a_genomewide.{png,pdf}`
from `data/hprc25272-wf.CHM13.100kb-xm5-id098-l10000-o3000.tsv.gz` (2026-12-11: its PNG differs from the submitted one only in
the three relabeled legend entries). The external `pangenome/HPRCv2` script `plot-impg-coverage.inter-chr-map.R` draws other
insets from an older table and is not the source of the paper panel.

## VENDORED: copied, not computed

```bash
# ED1 (submitted Fig. 3): the May 2026 UCSC hs1 panels (slides/chm13-phr-ucsc-browser/_assets/ucsc/panels/, from
#   slides/chm13-phr-ucsc-browser/_scripts/render_ucsc_browser_suite.py) without their 1 px border, with the cut "S" of
#   "SEDEF Segmental Dups" completed from the "S" of "Scale" in the same image (6 white columns added on the left):
python3 submission/scripts/figures/fix_fig3_sedef_label.py

```

Fonts: the R figures drawn with `pdf()` (Fig. 3, ED3, ED7a,b) are written with the unembedded base-14 Helvetica (Fig. 1b and Fig. 2b use `cairo_pdf`, which embeds its fonts). After regenerating one, embed its fonts with `gs -q -dNOPAUSE -dBATCH -sDEVICE=pdfwrite -dPDFSETTINGS=/prepress -dEmbedAllFonts=true -dSubsetFonts=true -dCompatibilityLevel=1.6 -dAutoRotatePages=/None -dDownsampleColorImages=false -dDownsampleGrayImages=false -dDownsampleMonoImages=false -dAutoFilterColorImages=false -dAutoFilterGrayImages=false -dColorImageFilter=/FlateEncode -dGrayImageFilter=/FlateEncode -sOutputFile=OUT.pdf IN.pdf` (Nimbus Sans, metric-identical to Helvetica), then check `pdffonts submission/paper.pdf` lists no font with emb "no".
