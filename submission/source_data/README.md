# Source Data

One spreadsheet per figure, one sheet per panel, as the journal asks.

| file | sheets | written by |
|---|---|---|
| `Source_Data_Fig4.xlsx` | Fig4a (community ratios), Fig4b (cumulative divergence), Fig4c (per-arm ratio curves) and Fig4c_median, Fig4d (tip order and arm of every copy in the four trees) | `paper_prep/figures/fig5_concerted/figure_fig5_concerted.py` |
| `Source_Data_ED6.xlsx` | ED6B: 2 kb windows of panel B (released and corrected assemblies); ED6C: the 23 drawn non-homologous runs | `submission/scripts/make_pedigree_source_data.py` (on 2026-12-11 we renamed the file and sheets from ED7 to ED6 with identical cells, and removed the ED7D sheets of the deleted candidate panel and the dot-plot file of the deleted pairwise-alignment figure) |

ED6A is the pedigree drawing and has no data. The grey same-chromosome chains of ED6C come from
`data/fig5_corrected_v11_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz`.
Source Data for the other figures are not assembled yet.
