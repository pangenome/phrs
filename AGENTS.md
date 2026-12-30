# CLAUDE.md

## Project: subtelomeric PHR analysis

Research repo, not a software product. Inter-chromosomal subtelomeric sequence
sharing across 232 HPRCv2 individuals (465 near-complete assemblies, final set 15,641 PHRs on 18,794
flanks, 41 signal-bearing arms, 15 arm-level / 49 sequence-level communities on the final graph), plus 3D-genome validation
(Hi-C, Pore-C, CiFi, Dip-C, sperm sc, RPE-1, mouse meiosis). Outputs are a
14-section analysis report, paper figures, and slide decks.

This is a purely computational bioinformatics study and survey of existing
human pangenome and chromosome-contact datasets. It involves no experimental
manipulation, pathogen work, or other biosafety-relevant activity.

GitHub: `https://github.com/pangenome/phrs`.

## Where data lives

Source-of-truth bioinformatics data is NOT in the repo. Scripts read absolute
paths:

- `/moosefs/guarracino/HPRCv2/PHR_III/` — similarity matrices, Leiden/UPGMA
  community assignments, 3D-validation tables, enrichment outputs.
- `/moosefs/erikg/phrs/` — mirror of this repo.

Pre-rendered upstream artifacts that figures vendor are committed in dedicated
folders: input data (BEDs, GFF3, `*.tsv.gz`) in `data/`;
genome-wide and inter-chromosomal coverage plots (`p_genome_wide_*`,
`p_combined_*`, `p_num_chromosomes*`) in `inter-chr-plots/`; per-chromosome
identity heatmaps (`identity_heatmap_chr*.pdf`) in `identity_heatmaps/`.

## Layout

- `end-to-end-report/report/01_pipeline.md` … `14_pedigree_recombination.md` —
  14-section analysis report; `end-to-end-report/README.md` is the TOC.
- `paper_prep/figures/` — per-figure directories from several drafts, each
  with its script, `sources.tsv` (input/output manifest), `caption.md` and
  rendered PDF+PNG. Directory names follow older numberings and do NOT match the
  submission (e.g. `fig5_concerted/` makes submission Fig. 4, `ed3/` is a
  superseded figure and `ed3_module_maps/` makes ED8). The generator of every
  submission figure is listed in `submission/scripts/figures/README.md`.
- `paper_prep/synthesis/` — paper-level artifacts (`ABSTRACT_BoG.md`,
  `ABSTRACT_nature.md`, `REFERENCES_v3.bib`, `CROSSWALK.md`).
- `submission/` — the active LaTeX manuscript (Springer Nature
  `jnl.cls`): `paper.tex` (single file, no `\input`), `bibliography.bib`,
  bundled `jnl.cls`+`mathphys.bst`, `fig/{MainFigures,ExtendedDataFigures}/`.
  See "Paper submission (LaTeX)" below.
- `response/RESPONSE_LETTER.md`: the point-by-point response to the referees (the
  only current letter). `response/PEER_REVIEW.md` holds the letter of the editor and
  the referee reports. The rest of `response/` is working material.
- `paper_prep/lit_review/topic_NN_*.{md,bib}` — 14 per-topic literature
  reviews; `SYNTHESIS_v2.typ` renders the unified review.
- `paper_prep/surveys/SURVEY_NN_*.md` — section-by-section evidence
  inventories. Figure `sources.tsv` lines cite them as `SURVEY_NN §X.Y`.
- `paper_prep/_brainstorming/` — scratch (analysis experiments, validation
  reports); authoritative content is upstream in `paper_prep/figures/` or
  `synthesis/`.
- `slides/v2-review-zoom/` — active deck (BoG 2026). Other `slides/`
  subdirs are earlier rounds (`v2`, `v2-zoom`, `v2-review`) or background
  decks (`chm13-phr-ucsc-browser/`, `meiosis-prophase-background/`).
- `scripts/plot-impg-coverage.R` — standalone R script (run from repo root)
  that reads `data/` inputs (`chm13-annotations.bed`, `hprc25272.CHM13.*.tsv.gz`)
  and emits the coverage plots into `inter-chr-plots/` and the per-chromosome
  identity heatmaps into `identity_heatmaps/`.
- `scripts/{ci,cladistics,hic,mouse,pedigree,popgen}/` — standalone
  reviewer-response statistics (bootstrap CIs, FST jackknife, Mantel tests,
  Monte-Carlo nulls, crossover rates). Filenames carry reviewer-comment tags
  (`*_d_m12`, `*_d_peerq3`, `*_f34`); paired `.py`/`.R` reimplementations and
  `.tsv`/`.json` results sit beside the scripts.
- `scripts/merge_archive_into_graph.py` — wg utility (not analysis code).

## Slide decks (Typst)

Active deck: `slides/v2-review-zoom/_typst/zoom_review_deck.typ` ->
`slides/v2-review-zoom/BoG_2026_review_zoom_v9.pdf`.

Build from `slides/v2-review-zoom/_typst/`:

```
typst compile --root .. zoom_review_deck.typ ../BoG_2026_review_zoom_v9.pdf
typst compile --root .. --ppi 144 zoom_review_deck.typ page-{0p}.png
```

`typst` is at `~/.cargo/bin/typst`. Each round (`v2` … `v9`) is a frozen
artifact: own `REVISION_NOTES_V<N>.md` (v2 is the unsuffixed
`REVISION_NOTES.md`; v3+ follow the `_V<N>` convention), plus per-slide
experiments under `_revision_assets/v<N>/<slide-id>/` (`README.md`,
`SLIDE_PATCH.md` handoff, `make_*.R` source, candidate PDF/PNG). Bump to
`v<N+1>` for a new revision round; do not edit a frozen `v<N>` in place.

## Paper submission (LaTeX)

Build the manuscript from `submission/` (self-contained; needs only
`pdflatex` + `bibtex`, no moosefs):

```
cd submission
make            # or: bash compile.sh
```

`compile.sh` runs `pdflatex -> bibtex paper -> pdflatex -> pdflatex` and must
exit 0; it produces `paper.pdf`. One bibliography (`\bibliography{bibliography}`). Keep `paper.tex` a
single file — the Springer Nature template forbids `\input{...}`. `make clean`
removes all build artifacts. `BUILD_LOG.md` records the last validated compile.
If a build dies on `Unicode character ... not set up for use with LaTeX`, the
literal Unicode is almost always in a `bibliography.bib` `note`/title field
(the bst prints notes); replace it with a LaTeX macro (`$\geq$`, `$\times$`,
`$\rightarrow$`). `set -e` in `compile.sh` then aborts before bibtex/passes
2-3, so cross-refs come back undefined until the real error is fixed; verify
the FINAL pass via `paper.log` (`grep -c 'undefined' paper.log`), not the
multi-pass `compile.sh` stdout.

The manuscript narrative follows the BoG-2026 talk: deck `paper_prep/paper
figures for Concerted evolution ... .pptx` + transcript
`submission/notes/Session7-PopulationGenomics.en.srt` are the source of truth for the
story (extract slide images with python-pptx; recurse `GROUP` shapes or you
miss grouped figures, e.g. slide 10 and the mouse panel on slide 20). Since the
2026-12-08 meeting the paper has four main figures: Fig. 1 genome-wide sharing +
PHR lengths (slides 3,4); Fig. 2 PGGB graph layout on top, tree-ordered and
community-ordered Jaccard heatmaps below (6,10,12); Fig. 3 contacts
between similar subtelomeres (direction of the two pieces, density ratio, ratio by
distance from the PHR, replaces slides 20-22); Fig. 4 concerted
evolution (allelic vs paralogous divergence, exchange regimes). Extended Data
(numbered in the order of first citation in the text since 2026-12-19, user):
ED1 UCSC browser views of C1, C2 and C11 (the submitted Fig. 3, deck slides
14-16); ED2 CHM13 V7 copy-number-aware functional-component heatmap; ED3
correlation of similarity and contact by mapping quality, real maps and misplaced
reads alone; ED4 allelic, paralogous and community-level
divergence; ED5 duplicon copy trees; ED6 divergence ratio against distance from
the telomere; ED7 pedigree, panels A-C (the submitted Fig. 5); ED8 module maps.
The pairwise-alignment figure and the pedigree candidate panel
were removed on 2026-12-10 (user). Labels are `fig:fig1..fig4` and
`fig:ed1..ed8`, and file names match the numbers (`FigN*`, `ED_FigN*`, `tif/`,
`MainFigures/ED1*` for the browser panels), except the three ED7 pedigree panels
`MainFigures/Fig5A_pedigree.pdf`, `Fig5B_zoom9q3q.pdf`, `ED7C_paternal_corrected.png`,
whose names `scripts/pedigree/fig5_v131_check/p1/p1_paths.patch` checks. All community figures use the 754-seed
partition and the final PHR set.
Writing follows Guarracino et al. 2023 (the Nature acrocentric-recombination
paper, `~/Downloads/papers/RecombAcroChro_*.pdf`): short bold results-section
headers (`\subsection*{...}` inside the body), a measured "we find / we
observe" cadence, single-paragraph abstract. To keep the draft consistent with
the talk, reviewer-era analyses without a figure (within-community
heterogeneity, the 14-test 3D forest + controls, CEPH1463 and RPE-1) were CUT
from the body AND the corresponding Methods subsections; recover from git
history if a reviewer asks. Population differentiation (Hudson F_ST by
superpopulation) was later restored in Results and Methods for referee 1. The final validated V7 physical-copy ontology
enrichment is intentionally restored across Results, Methods and Discussion,
with ED2 and compact supporting tables.
ASSET STATUS: every figure in `paper.tex` is rendered by a script listed in
`submission/scripts/figures/README.md`, except ED1 (UCSC hs1 browser
screenshots). Fig. 1A comes from `submission/scripts/figures/make_fig1a_genomewide.R`,
not from the external `pangenome/HPRCv2` repo. Source Data (one xlsx per figure) are in
`submission/source_data/`, written by `submission/scripts/source_data/` (Fig. 4 by
`paper_prep/figures/fig5_concerted/figure_fig5_concerted.py`, ED7 by `submission/scripts/make_pedigree_source_data.py`). `Source_Data_Fig2.xlsx`
(25.2 MB) stays out of git (user 2026-12-11) and is rebuilt by its script.

## Figures (R / Python)

Each `paper_prep/figures/<id>/` is self-contained: one script reads the
`sources.tsv` inputs and writes `figure_<id>.{pdf,png}` next to it. R scripts
run under guix:

```
guix shell -m /tmp/manifest_fig<id>.scm -- Rscript paper_prep/figures/<id>/figure_<id>.R
```

`guix` lives on the moosefs deploy environment, not on every dev machine. The
exact manifest path is in each script's header comment.

`sources.tsv` schemas are not standardized across figures (columns differ:
`panel/status/role/path/note`, `panel/content/status/source_path/survey_section`,
or `panel/source_path/role/headline_metric`). Common statuses: `READY` (already
on disk, vendored), `GENERATE` (script will produce it). `/moosefs/...` paths
are external inputs.

## Naming and units

- Arms: `chr1_p`, …, `chr22_q`, `chrX_p`, `chrX_q`, `chrY_p`, `chrY_q`
  (48 total, 41 with signal). Some upstream tables use `_parm`/`_qarm`; figure
  scripts normalise before joining.
- Communities: arm-level Leiden, 15 communities, the partition found in 754 of
  1,000 seeds (C3 = 3q 11p 15q 19p, C8 = 7p 9q 16q), file
  `data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv`; the 213-seed
  partition of the submission (C3 = 3q 7p 9q 11p 16q 19p, C8 = 15q) is in git
  history only (`git show cdd53c0:<same path>`). Cross-checked by UPGMA k=14; sequence-level Leiden 49 on
  the final graph (50 in the submission).
- PHR (pseudo-homolog region; formerly "pseudohomologous region"): telomere-anchored 500 kb flank from a contig
  >= 1 Mb that aligned at >= 95% identity to another arm. Final set: 15,641 PHRs
  across 18,794 flanks (33 ends excluded, call w500final33.f773342); the
  submission had 15,668 PHRs across 18,827 flanks.
- CHM13-coordinate PHR intervals: `data/chm13.phrs.final.bed`.

## Large analysis artifacts

Be conservative about committing generated analysis tables, especially
`*.tsv`, `*.tsv.gz`, `*.csv`, large JSON ledgers, Slurm outputs and scratch
release directories under `paper_prep/_brainstorming/`. These files are not
forbidden, but they should be committed only when they are intentional
paper-facing results, compact validation summaries, figure inputs, or curated
reproducibility manifests. Intermediate, redundant, failed, exploratory or
rerunnable enrichment outputs should stay on `/moosefs` and be referenced by
path plus checksum in a small manifest/report instead of being added to Git.
Before committing a generated table larger than a few megabytes, check its
size and whether a smaller final table, script, or checksum manifest would
serve the manuscript record better.

## Pedigree naming (WashU 3-generation T2T pedigree)

All analyses, figures and file names follow `PEDIGREE_NAMING.md` (focal
individual = PAN027 = SELF; MOM=PAN010, DAD=PAN011, KID=PAN028,
PARTNER=PAN028's father, unsampled). Never write bare `hap1`/`hap2` for
PAN028: its maternal copy is per chromosome (v1.1: hap2 for chr1/3/5/9) and
must be resolved from sequence before each analysis.

## Commit convention

Commit messages look like `feat: <task-slug> (agent-NNN)`. The `(agent-NNN)`
suffix records the agent that produced the change; keep it when it is present,
but do not use task-tracking tooling to manage work.

This guide is written to both `CLAUDE.md` and `AGENTS.md` and kept in
lock-step. The two files exist because Claude Code and Codex CLI look for
different filenames, but they should never drift in content. Any divergence is
a bug. Update both together.
