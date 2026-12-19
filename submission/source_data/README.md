# Source Data

One spreadsheet per figure, one sheet per panel, as the journal asks. Each sheet holds the values drawn in the panel,
after the same filters, ordering and transforms as the figure generator (`submission/scripts/figures/README.md`).
Run every script from the repo root. Each script logs its inputs and rows kept and dropped, and checks the caption numbers.

| file | sheets | written by |
|---|---|---|
| `Source_Data_Fig1.xlsx` | Fig1a (31,185 CHM13 100 kb windows with partner counts, the region track and the three inset matrices), Fig1b (PHR length bins per arm) | `submission/scripts/source_data/make_source_data_fig1.py` |
| `Source_Data_Fig2.xlsx` (25.2 MB, not in git, rebuild with the script) | Fig2a (one row per graph node: both end coordinates as drawn, community, color), Fig2b (similarity matrix in tree and community order, dendrogram, community bands) | `submission/scripts/source_data/make_source_data_fig2.py` |
| `Source_Data_Fig3.xlsx` | Fig3a (2,830 HG002 Pore-C PHR pairs), Fig3b (77 x 77 matrix in drawn order, community blocks), Fig3c (1,135 zygotene pairs), Fig3c_trajectory | `submission/scripts/source_data/make_source_data_fig3.py` |
| `Source_Data_Fig4.xlsx` | Fig4a (community ratios), Fig4b (cumulative divergence), Fig4c (per-arm ratio curves), Fig4c_median, Fig4c_community (community medians over ends, equal to the community rows of ED6b), Fig4d (tip order and arm of every copy in the four trees) | `paper_prep/figures/fig5_concerted/figure_fig5_concerted.py` |
| `Source_Data_ED1.xlsx` | ED1a-c (browser window, PHR interval, partner chromosomes and UCSC position of each screenshot) | `submission/scripts/source_data/make_source_data_ed8.py` |
| `Source_Data_ED2.xlsx` | ED2 (6 functional classes x 48 chromosome ends in drawn order, community row) | `submission/scripts/source_data/make_source_data_ed2.py` |
| `Source_Data_ED3.xlsx` | ED3a (CHM13 Hi-C, 688 pairs), ED3b (HG002 Hi-C, 2,830), ED3c (HG002 CiFi, 2,757) | `submission/scripts/source_data/make_source_data_ed1.py` |
| `Source_Data_ED4.xlsx` | ED4a-ED4d | `submission/scripts/source_data/make_source_data_ed4.py` |
| `Source_Data_ED5.xlsx` | ED5 (tip order and arm of every copy, 25 trees), ED5_trees (per-tree counts and Newick topology) | `submission/scripts/source_data/make_source_data_ed7.py` |
| `Source_Data_ED6.xlsx` | ED6a (per-arm curves and median), ED6b (the 350 drawn end curves and community medians), ED6c and ED6c_box | `submission/scripts/source_data/make_source_data_ed5.py` |
| `Source_Data_ED7.xlsx` | ED7b, the 2 kb windows of panel B (released and corrected assemblies), and ED7c, the 23 drawn non-homologous runs | `submission/scripts/make_pedigree_source_data.py` with the WashU v1.3.2 settings in its header (`PSD_REL`, `PSD_CORR`, `PSD_RUNS=data/PAN027pat_vs_PAN011_joint.v132.whole_genome_ribbon_runs.tsv`, `PSD_SHIFT=7731`, `PSD_CORR_SHIFT=67`), numbers stored as numbers since 2026-12-18 (on 2026-12-11 we renamed the file and sheets from ED7 to ED6 with identical cells, on 2026-12-19 from ED6 to ED7 with identical cells when we numbered the Extended Data figures in the order of first citation, and on 2026-12-11 we removed the ED7D sheets of the deleted candidate panel and the dot-plot file of the deleted pairwise-alignment figure) |
| `Source_Data_ED8.xlsx` | ED8 (one row per 25 kb tile of the 12 drawn ends, own community, partner arm, partner community, aligned bp, block and its label) | `submission/scripts/source_data/make_source_data_ed3.py` |

The script file names keep the numbering before 2026-12-19, so `make_source_data_ed1.py` writes `Source_Data_ED3.xlsx`, `make_source_data_ed3.py` writes ED8, `make_source_data_ed5.py` writes ED6, `make_source_data_ed7.py` writes ED5 and `make_source_data_ed8.py` writes ED1.

ED7a is the pedigree drawing and has no data. The gray same-chromosome chains of ED7c come from
`data/fig5_v132_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz` (WashU v1.3.2, scan with each assembly's own centromere, `scripts/pedigree/fig5_v131_check/cenfix/`).

Inputs outside the repo are on `/moosefs` and are read with `--json`. We built the sheets on 2026-12-11 from local copies with these sha256 checksums (on 2026-12-18 we changed the spelling of labels in Fig1, Fig3, Fig4, ED5, ED6 and ED8 (numbering of 2026-12-19) and the C9 color in Fig2, values unchanged):

| figure | input | sha256 |
|---|---|---|
| ED4 | `/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/final/divergence/hprc_het.json` | `64dc4ea7fc679456983afaac665732659709fb53cb04ddc3e61b772cfd02f40a` |
| ED5 | `/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/dup_scipy/final/duplicon_monophyly_pangenome.json` | `200e72bbee8b55867d2404d9065294728fa0554a25d166e4d62651d2bfc9d83c` |
| ED6 | `/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/final/divergence/telomere_end_curves.json` | `024b404df12c0795f66bac0bcfe1636b6e130552c81abc8ca8e7f30a6bb23a03` |
