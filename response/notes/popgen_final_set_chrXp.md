# Popgen on the final set: why chrX_p cross-arm went from 305/327 to 2/327 (2026-12-09)

Inputs: /moosefs/guarracino/HPRCv2/PHR_III/popgen_final33/affinity.{old,final}.tsv (jobs 2973896 old graph, 2973897 final33 graph, scripts/popgen/cross_arm_affinity.py), fst/{reg,fin}.*.tsv (scripts/popgen/fst_from_affinity.py), labels data/hprcv2.sample_superpopulation.tsv.

A sequence is cross-arm when affinity = mean distance to its own arm / mean distance to the nearest other arm of its community is > 1.0.
In C15 (chrX_p + chrY_p, the PAR1 ends) the nearest other arm of every Xp sequence is Yp and vice versa, and the two arms carry the same PAR1 sequence, so the ratio sits at 1 with a narrow spread.

| | old graph | final33 graph |
|---|---|---|
| chrX_p affinity min / median / max | 0.982 / 1.034 / 1.120 | 0.897 / 0.967 / 1.006 |
| chrX_p cross (> 1.0) | 305 of 327 | 2 of 327 |
| chrY_p affinity min / median / max | 0.900 / 0.933 / 1.026 | 0.989 / 1.036 / 1.121 |
| chrY_p cross (> 1.0) | 10 of 92 | 90 of 92 |
| Xp mean distance own arm / Yp | 0.299 / 0.289 | 0.213 / 0.224 |

The whole Xp distribution moved from just above 1 to just below 1, and Yp the other way. Per sequence the order is kept: Spearman rho old vs final 0.869 (304 Xp sequences in both tables) and 0.800 (89 Yp).
The superpopulation pattern is also kept: on Xp AFR has the lowest median affinity in both graphs (old AFR 1.014 vs AMR 1.100, EAS 1.090, EUR 1.047, SAS 1.069; final AFR 0.919 vs 0.979, 0.970, 0.952, 0.969).
What changes is only which side of the 1.0 cut the sequences fall on. In the old graph the 22 Xp sequences below 1.0 were 21 AFR, so the Fisher test of cross vs self by superpopulation was significant (p_BH 0.0004); in the final graph 325 of 327 are below 1.0 and the test has nothing to split (p_BH 0.63).
Xp and Yp cross-arm counts fall by 223 (315 to 92), which is more than the total change 2,484 to 2,282 (-202): the other arms gain 21.

Blocks with BH < 0.05: old graph 10, final 6. The 4 lost: C15/chrX_p and C15/chrY_p (the cut above), C1/chr10_q (Fisher p 0.019 to 0.057, BH 0.125), C11/chr6_q (p 0.0006 to 0.029, BH 0.075).
Conclusion: the binary cross-arm label at 1.0 is not informative for PAR1, where both arms are one sequence; the F_ST blocks on the final set should be reported as 6, and the PAR1 change explained as a threshold effect, not a loss of population structure.
