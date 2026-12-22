# Supporting material

`Fig5_pedigree_runs.tsv` lists the 137 runs that the pedigree scan calls between non-homologous chromosomes in the three WashU transmissions (PAN011 grandfather to PAN027 mother, PAN010 grandmother to PAN027 mother, PAN027 mother to PAN028 granddaughter), on the assemblies v1.3.2 that we corrected with each person's own long and short reads (Extended Data Fig. 7).
`scripts/pedigree/fig5_v131_check/wholecmp/make_run_table.py` writes it.
Columns:
- transmission, run, category, query and donor intervals (0-based, end excluded, in the corrected assemblies), length, query and donor arm, mean identity to the own and to the other chromosome.
- `whole_run_exact`: 1 if the parent's own chromosome holds the sequence of the whole run without a difference. `windows` and `windows_exact`: 2 kb windows of the run, and those that the own chromosome holds exactly. `own_exact_bp`: length of the exact match to the own chromosome that contains the run.
- `own_differences`, `donor_differences`: bases that differ in the minimap2 alignment to the own and to the other chromosome.
- `verdict`: `inherited` (own chromosome identical or closer), `other` (other chromosome closer) or `PAR1`.
- `direct_scan`: 1 if the second scan, without a mapping filter, also finds the run. Extended Data Fig. 7c draws these.
- Merqury error k-mers observed and expected in the query and donor intervals.

## Extended Data Figure 2 copy-number ontology tables

`ED_Fig2_supported_ontology_terms.tsv` contains exactly the 189 primary
midpoint-supported exact V7 `(collection, relation, term_id)` rows of the run on the
final PHR set (`data/chm13.phrs.final.bed`, job 2997034, `scripts/ci/ontology_final_phr.py`).
It is a field-preserving subset of that run's `TERM_RESULTS.tsv.gz`
(`/moosefs/guarracino/HPRCv2/PHR_III/matched_sd/ontology_final/out.2997034/v7final/`,
sha256 in `paper_prep/_brainstorming/chm13_copy_enrichment/ontology_final/LARGE_OUTPUTS_ON_MOOSEFS.sha256`),
ordered by the frozen integer `hypothesis_index`. The table retains the exact
physical-copy 2-by-2 counts, eligible-universe sizes, copy fractions, fold and
odds-ratio summaries, exact upper-tail P value, within-collection BH q value,
global Holm value, and support/background status. Each count is a
coordinate-distinct CHM13 GFF3 physical copy; two records of one gene on the same DNA count once
(`scripts/ci/one_copy_per_locus.py`), and copies are never collapsed by
gene name, functional source, family, locus family, duplicated segment,
community, or ontology provenance.

`ED_Fig2_arm_functional_components.tsv` is the complete six-class by 48-end
physical-copy matrix plotted in Extended Data Fig. 2 (288 data rows). Rows are
ordered by display class and then by the figure's `community_order_position`:
C1 through C15, similarity-tree order within each community, followed by the
seven no-signal arms. These six classes are post-inference display summaries of
the exact supported terms. They add no hypotheses, P values, or support calls.

Both tables are rebuilt deterministically from retained V7 and community
attribution artifacts by running:

```bash
ED2_V7_DIR=/moosefs/guarracino/HPRCv2/PHR_III/matched_sd/ontology_final/out.2997034/v7final \
  ED2_HEATMAP_DIR=/moosefs/guarracino/HPRCv2/PHR_III/matched_sd/ontology_final/out.2997034/heatmap \
  ED2_SUPPORTED=189 ED2_K=173 ED2_N=31893 python3 submission/scripts/make_ed2_supporting_material.py
```

Without the five variables the script rebuilds the tables of the frozen V7 release on the 37-interval PHR BED (209 terms, K = 187).

Stable repository paths:

- <https://github.com/pangenome/phrs/blob/main/submission/supporting_material/ED_Fig2_supported_ontology_terms.tsv>
- <https://github.com/pangenome/phrs/blob/main/submission/supporting_material/ED_Fig2_arm_functional_components.tsv>
- <https://github.com/pangenome/phrs/blob/main/submission/scripts/make_ed2_supporting_material.py>

## Supplementary Tables

The three Supplementary Tables are byte copies of repository data files (check with `cmp`).

- `Supplementary_Table_1_superpopulation_descriptives.tsv` = `data/hprcv2.phr_superpop_descriptives.tsv` (`scripts/popgen/phr_superpop_descriptives.py`): per superpopulation, individuals, haplotypes, flanks, PHRs, fraction of flanks with a PHR, arms with PHRs, median PHR length and PHRs that reach the 500 kb flank edge, on the final PHR set (18,794 flanks, 15,641 PHRs).
- `Supplementary_Table_2_superpopulation_community_shares.tsv` = `data/hprcv2.phr_superpop_community_shares.tsv` (`scripts/community_rerun/partition_impact.py`, 754-seed partition): per arm-level community, the PHRs of each superpopulation and their fraction of that superpopulation's PHRs.
- `Supplementary_Table_3_detection_power.tsv` = `data/hprcv2.detection_power_grid.tsv`: per-arm detection power, 90 conditions (10 arms, insert 5, 20 or 50 kb, identity 0.95, 0.97 or 0.99), 40 spiked haplotypes per condition, with the number of haplotypes whose call found the insert fully and at all.
