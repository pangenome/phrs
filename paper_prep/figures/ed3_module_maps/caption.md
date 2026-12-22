# Extended Data Figure 3 - Subtelomeric module maps and module architecture

**Module maps.** Each chromosome end is cut into 25 kb bins; each bin is labelled with the
partner arm that contributes the most aligned base pairs to it, aggregated across 232
individuals and CHM13 in the HPRCv2 all-vs-all flank alignments. Fill colour is that partner's arm-level
Leiden community (C1-C15), and every block carries the label of its partner arm. Rows are the 12 ends with the most labelled bins, with their own community in brackets (p arms in red, q arms in blue), and grey marks bins without a partner. 26 of the
46 arm ends receive enough inter-arm alignment to be tiled; the most frequent top partners are
the acrocentric p-arms (chr14p, chr22p).

**What the panel shows about architecture.** The shared modules vary in order but are
consistent in orientation. Across 757 arm pairs and 9.5 Gbp of inter-arm alignment, 98.6% of
matched base pairs lie in the same orientation relative to the telomere (P-P 97.8%, Q-Q 100.0%,
P-Q 98.4%, with homolog-versus-homolog pairs excluded); the per-pair median is 100% and only
7 of 757 pairs fall below 90%. Order is not conserved: concordance across shared partners is
negligible and does not improve within communities. What tracks community membership is the
module repertoire (Jaccard 0.81 within versus 0.58 between communities, communities permuted over the arms, two-sided
p = 2e-5) and the length of shared blocks (median 13.9 versus 9.9 kb).

Sources: HPRCv2 all-vs-all telomeric flank alignments; `scripts/cladistics/arm_module_{tiling,
order,blocks}.final33.freq754.tsv`, `arm_module_orientation.final33.tsv` (alignments without the 33 excluded flanks); `data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv`.
