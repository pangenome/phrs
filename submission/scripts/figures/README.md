# submission/scripts/figures — main-figure generators

Reproduces every manuscript figure from inputs already in the repo (`data/`,
base R, no moosefs). Run from the repo root unless noted, then rebuild:
`( cd submission && make )`.

## What is computed vs copied

**9 figures are COMPUTED from `data/`** (a script plots them from numbers).
**7 image files are VENDORED — copied, NOT computed here** (Fig3's 6 browser
panels + Fig5): they are screenshots / pre-rendered PDFs whose generators need
the live UCSC browser or off-repo moosefs data, so only the rendered images
live in the repo.

| Figure | How | Generator / source |
|---|---|---|
| Fig1a | computed | HPRCv2 repo `plot-impg-coverage.inter-chr-map.R` (external clone) |
| Fig1b | computed | `make_fig1b_lengths.R` (here) — per-end PHR length heatstrip (terminal 500 kbp, 10 kbp columns, q arms flipped); input `data/all-vs-all.1Mb.p95.id95.len.tsv` |
| Fig2a | computed | `make_fig2a_pggb_layout.R` (here) — odgi layout main component, nodes colored by arm-level Leiden community (same palette as Fig2b); inputs `data/fig2a_pggb_layout.og.lay.tsv.gz` + `data/fig2a_node_community.tsv.gz` |
| Fig2b+2c | computed | `make_fig2bc_jaccard_heatmaps.R` (here) — one combined `Fig2bc_jaccard` file, both panels + one shared legend |
| Fig4a | computed | `make_fig4a_human_scatter.R` (here) — HG002 Pore-C all-points (single panel); full 2-panel HG002+CHM13 kept in `_backup/make_fig4a_human_scatter_full.R` |
| Fig4b | computed | `make_fig4b_porec_community.R` (here) — Pore-C matrix + community colour bands/labels |
| Fig4c | computed | `make_fig4c_mouse_zygotene.R` (here) — mouse all-points 20 kb: zygotene scatter + per-stage per-pair Spearman trajectory (peaks at bouquet); was ED1 |
| ED1 | computed | `make_ed1_human_contacts.R` (here) — 3-panel all-points replicate of Fig4a across genomes/assays (CHM13 Hi-C, HG002 Hi-C, HG002 CiFi), 50 kbp |
| **Fig3a/b/c (6 PNG)** | **VENDORED (not computed)** | UCSC hs1 browser screenshots in `slides/chm13-phr-ucsc-browser/_assets/ucsc/panels/` |
| **Fig5 (PDF)** | **VENDORED (not computed)** | `end-to-end-report/pedigree-plots/washu/...untangle.pdf` |

`paper.tex` includes vectors (`.pdf`) for every computed panel except Fig2a
(`.png`); Fig2b/2c are a single combined `Fig2bc_jaccard.pdf`; the vendored
Fig3 panels are `.png`.

## Computed — scripts here (location-aware, run from anywhere)

```bash
Rscript submission/scripts/figures/make_fig1b_lengths.R           # Fig1b  per-end PHR length heatstrip (terminal 500 kbp, 10 kbp columns, q arms flipped)
Rscript submission/scripts/figures/make_fig2a_pggb_layout.R --layout data/fig2a_pggb_layout.clean28.og.lay.tsv.gz --node-comm data/fig2a_node_community.clean28.tsv.gz --anchor-nodes data/fig2a_anchor_nodes.clean28.tsv --rotate 152   # Fig2a  graph without the 28 excluded ends (2026-11-28); without options it redraws the March graph
Rscript submission/scripts/figures/make_fig2a_pggb_layout.R --layout data/fig2a_pggb_layout.final33.og.lay.tsv.gz --node-comm data/fig2a_node_community.final33.freq754.tsv.gz --anchor-nodes data/fig2a_anchor_nodes.final33.tsv --rotate 332   # Fig2a  final graph (33 ends excluded), 754-seed partition (2026-12-09). Inputs: scripts/community_rerun/fig2a_inputs.sbatch steps; anchors from the clean28 nodes by scripts/community_rerun/fig2a_anchor_translate.sh, except PAR1: the CHM13 SHOX node lies in the separate PAR1 component, so we used the C15 node of the main component with most C15 nodes within 3 kb of layout distance (456657)
Rscript submission/scripts/figures/make_fig2bc_jaccard_heatmaps.R data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.freq754.tsv paper_prep/figures/fig1/architecture_per_arm.tsv data/chm13.phrs.bed data/all-vs-all.1Mb.p95.id95.len.final33.tsv data/chm13.chrom.sizes   # Fig2bc on the final graph (33 ends excluded) with the 754-seed partition (2026-12-09); the clean28 inputs with data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv redraw the previous panel; without arguments it redraws the March matrix
DATA_DIR=data/final33 Rscript submission/scripts/figures/make_fig4a_human_scatter.R      # Fig4a  HG002 Pore-C all-points rho=0.376 n=2830 (single panel), tables from the final graph (33 ends excluded, pggb_final33/cascade/seqlevel); without DATA_DIR it uses the March tables in data/
DATA_DIR=data/final33 Rscript submission/scripts/figures/make_ed1_human_contacts.R     # ED1    3-panel replicate on the final graph: CHM13 Hi-C 0.738/688, HG002 Hi-C 0.618/2830, HG002 CiFi 0.198/2757 (20 kbp); without DATA_DIR it uses the March tables in data/
FIG4B_MATRIX=data/final33/hg002_porec_contact_matrix_20000bp.tsv FIG4B_GLOBAL=data/final33/hg002_porec_global_test_20000bp.tsv Rscript submission/scripts/figures/make_fig4b_porec_community.R    # Fig4b  Pore-C contact matrix ordered by sequence community, final PHR set (B/W 0.056)
Rscript submission/scripts/figures/make_fig4c_mouse_zygotene.R     # Fig4c  mouse 20kb per-pair: zygo rho=0.614 n=1135; trajectory lepto/zygo/pachy/diplo 0.419/0.614/0.576/0.245 (needs the 4 mouse_*_phr_20000bp_seqlevel.tsv)
```

These resolve `data/` and `submission/fig/` from their own path (override with
`DATA_DIR=` / `OUT_DIR=`). Fig4a (HG002 Pore-C) and ED1 (CHM13 Hi-C) are each one
dot per inter-chromosomal PHR sequence pair, single-sample (a sample's own PHRs
vs its own length-normalised contact). The full 2-panel HG002+CHM13 version of
the old Fig4a is preserved in `_backup/make_fig4a_human_scatter_full.R`.

## Computed — deck generators (migrated)

Fig1b and Fig2a were previously rendered by frozen slide generators under
`slides/v2-review-zoom/_revision_assets/` and copied in. Both are now built
directly by `make_fig1b_lengths.R` and `make_fig2a_pggb_layout.R` above (the
frozen slide assets are left untouched for provenance;
`paper_prep/20260521_pptx-slide-image-provenance.md`).

## Computed — Fig1a (external `pangenome/HPRCv2` repo)

Cloned at `/home/guarracino/Dropbox/git/HPRCv2`; script + inputs
(`data/hprc25272-wf.CHM13.100kb-xm5-id098-l50000.tsv.gz`,
`data/chm13-annotations.bed`) are all there.

```bash
( cd /home/guarracino/Dropbox/git/HPRCv2 && Rscript scripts/plot-impg-coverage.inter-chr-map.R )
cp /home/guarracino/Dropbox/git/HPRCv2/p_interchrom_karyogram_count_rainbow_inset.100kb.pdf \
   submission/fig/MainFigures/Fig1a_genomewide.pdf
```

## VENDORED — copied, not computed

```bash
# Fig3 — the May 2026 UCSC hs1 panels (slides/chm13-phr-ucsc-browser/_assets/ucsc/panels/, from
#   slides/chm13-phr-ucsc-browser/_scripts/render_ucsc_browser_suite.py) without their 1 px border, with the cut "S" of
#   "SEDEF Segmental Dups" completed from the "S" of "Scale" in the same image (6 white columns added on the left):
python3 submission/scripts/figures/fix_fig3_sedef_label.py

# Fig5 — pedigree untangle (generator is off-repo on moosefs; only the PDF is here)
cp end-to-end-report/pedigree-plots/washu/PAN027.maternal_hap1_from_PAN010_mother.untangle.pdf \
   $M/Fig5_pedigree_untangle.pdf
```
