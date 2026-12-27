# Tables of the paper

All coordinates of CHM13 are on CHM13v2.0. A flank is the last 500 kb of a chromosome end, a PHR (pseudo-homolog region) is the part of it that another chromosome arm shares.
The final set has 18,794 flanks and 15,641 PHRs. The submitted version (2026-08-05) had 18,827 flanks and 15,668 PHRs, and its tables are listed apart, because some names differ only by one word.
Steps are those of `README.md` in the main folder.

## Tables of the final set

| file | content | step |
| --- | --- | --- |
| `all-vs-all.1Mb.p95.id95.len.final33.tsv` | one row per flank: PHR start and end, chromosomes and arms that share it (Figs. 1b and 2b) | 4 |
| `chm13.phrs.final.bed` | the 38 PHRs of CHM13 | 4 |
| `hprc25272-wf.CHM13.100kb-xm5-id098-l10000-o3000.tsv.gz` | survey of the whole genome in windows of 100 kb: haplotypes and identity per chromosome (Fig. 1a) | 1 |
| `hprc25272-wf.CHM13.100kb-xm5-id098-l10000-o3000-qend.tsv.gz` | the same survey in windows counted from the q-arm telomere | 1 |
| `hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv` | distance (1 - Jaccard similarity) between the 41 arms with PHRs (Fig. 2b) | 6 |
| `hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv` | the 15 communities of arms | 6 |
| `fig2a_pggb_layout.final33.og.lay.tsv.gz`, `fig2a_node_community.final33.freq754.tsv.gz`, `fig2a_anchor_nodes.final33.tsv` | positions of the graph nodes, community of every node, nodes that carry a label (Fig. 2a) | 5, 15 |
| `final33/fig3_contacts/` | values drawn in Fig. 3 | 11 |
| `final33/*_20000bp*.tsv` | similarity and contact of pairs of PHRs in bins of 20 kb | 11 |
| `fig5_rel131_*`, `fig5_v132_*` | for every 2 kb window of the chromosomes that the mother (PAN027) inherited from her father (PAN011), his closest copy on the same chromosome and on another one, on the assemblies v1.3.1 and v1.3.2, with chromosome lengths (Extended Data Fig. 7) | 14 |
| `pedigree_v1.3.2/` | corrections that turn the pedigree assemblies v1.3.1 into v1.3.2, with its own `README.md` | 14 |
| `hprcv2.sample_superpopulation.tsv` | population and superpopulation of the 232 individuals, with the source of each label | 13 |
| `hprcv2.phr_superpop_descriptives.tsv`, `hprcv2.phr_superpop_community_shares.tsv` | PHRs per superpopulation, in total and per community (Supplementary Tables 1 and 2) | 13 |
| `hprcv2.detection_power_grid.tsv` | inserted segments found by the PHR call, by arm, length and identity (Supplementary Table 3) | 4 |
| `hprcv2.phr_vs_ambrosini2007.tsv` | PHRs of each chromosome end next to the duplicons of Ambrosini et al. 2007 | 4 |
| `hprcv2.16p_alleles.tsv` | short or long allele of the end of 16p in 439 haplotypes (`scripts/two_domain/README.md`) | - |
| `audit_sources/` | tables from which `scripts/ci/audit_response_numbers.py` recomputes the numbers of the paper, one folder per topic, with the origin of every file in its `MANIFEST.tsv` | all |

## Public annotation of CHM13

`chm13.chrom.sizes` (chromosome lengths), `chm13v2.0_cytobands_allchrs.bed` (cytobands), `chm13v2.0_RefSeq_Liftoff_v5.2.gff3.gz` (genes), `chm13-annotations.bed` (centromeres and other regions drawn in Fig. 1a).

## Tables of the submitted version

The paper does not use these tables, except where the response to the referees compares a new number with the submitted one. Some scripts still read them.

| file | content | table of the final set |
| --- | --- | --- |
| `all-vs-all.1Mb.p95.id95.len.tsv` | one row per flank, 18,826 rows because the 18q flank of NA18982 haplotype 1 is not in it | `all-vs-all.1Mb.p95.id95.len.final33.tsv` |
| `chm13.phrs.bed` | the 38 PHRs of CHM13. 25 of them end earlier than in the final set, 20 by 1 base and 5 by 15 to 130 kb, and the one of 7q starts 35 kb later | `chm13.phrs.final.bed` |
| `hprc25272-wf.CHM13.100kb-xm5-id098-l50000.tsv.gz`, `hprc25272.CHM13.w100kb-xm5-id098-l5k.tsv.gz` | survey of the whole genome with other minimum lengths, 50 kb and 5 kb | `hprc25272-wf.CHM13.100kb-xm5-id098-l10000-o3000.tsv.gz` |
| `hprcv2.1Mb.subtelo.arm_dist_matrix.tsv` | distance between arms | `hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv` |
| `hprcv2.1Mb.subtelo.arm-leiden.communities.tsv` | communities of arms, 7p, 9q, 15q and 16q in other communities than in the final set | `hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv` |
| `fig2a_pggb_layout.og.lay.tsv.gz`, `fig2a_node_community.tsv.gz`, `hprcv2.1Mb.telo_trimmed.p95.id95.fa.gz.6e0e250.11fba48.645f51d.smooth.final.og.lay.tsv` (the first file, not compressed) | graph layout | `fig2a_*.final33.*` |
| `human_*_seqlevel.tsv`, `human_seqlevel_sweep/`, `hg002_*`, `chm13_phr_pair_correlation.tsv` | contacts of human PHRs | `final33/`, `audit_sources/contact3d/` |
| `mouse_*_seqlevel.tsv`, `mouse_meiosis_sweep/`, `zuo2021_zygotene_phr_pair_correlation.tsv` | contacts of mouse PHRs in spermatocytes | `audit_sources/contact3d/mouse/` |
| `fig5_PAN*`, `fig5_washu.all-vs-all.1Mb.p95.id95.len.tsv` | pedigree: closest copies per window on the assemblies v1.1, and PHR calls on the 500 kb flanks | `fig5_v132_*`, `pedigree_v1.3.2/` |

## Tables of intermediate sets

No figure and no number of the paper comes from them.

- `*.clean28.*` and `clean28/`: 28 flanks excluded instead of 33.
- `fig5_corrected_v11_*` and `fig5_p1_*`: pedigree assemblies v1.1 and v1.3.1 with earlier corrections than those of v1.3.2.
- `ed4_pairwise.paf`, `ed4_pairwise_windows.fa`: alignments between pedigree chromosome ends.
