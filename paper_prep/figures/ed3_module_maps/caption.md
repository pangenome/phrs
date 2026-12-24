# Extended Data Figure 3 - Subtelomeric module maps and module architecture

**Module maps.** Each chromosome end is cut into 25 kb bins; each bin is labelled with the
partner arm that contributes the most aligned base pairs to it, aggregated across 232
individuals and CHM13 in the HPRCv2 all-vs-all flank alignments. Fill colour is that partner's arm-level
Leiden community (C1-C15), and every block carries the label of its partner arm. Rows are the 12 ends with the most labelled bins, with their own community in brackets (p arms in red, q arms in blue), and grey marks bins without a partner. 39 of the
46 arm ends have at least one bin with a partner; the most frequent top partners are
the acrocentric p-arms (chr14p, chr22p).

**What the panel shows about architecture.** The shared modules are consistent in
orientation and, within communities, similar in order. Across 490 pairs of arms (756 combinations of a CHM13 end and a partner arm) and 9.7 Gbp of inter-arm alignment, 98.7% of
matched base pairs lie in the same orientation relative to the telomere (P-P 97.9%, Q-Q 100.0%,
P-Q 98.4%, with homolog-versus-homolog pairs excluded); the median of the 756 combinations is 100% and only
7 of them fall below 90%. Order concordance across shared
partners is higher within communities than between them (median Spearman rho 0.77 versus 0.29, communities
permuted over the arms, two-sided p = 1e-5). Community membership also tracks the module repertoire (Jaccard 0.75 within versus 0.57 between communities, communities permuted over the arms, two-sided
p = 4e-5) and the length of shared blocks (median 14.6 versus 10.0 kb).

Sources: HPRCv2 all-vs-all telomeric flank alignments; `scripts/cladistics/arm_module_{tiling,
order,blocks}.final33.freq754.tsv`, `arm_module_orientation.final33.tsv` (alignments without the 33 excluded flanks); `data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv`.
