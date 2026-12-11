# Impact of switching to the most frequent Leiden partition (754 of 1,000 seeds), 2026-12-09

Partition file: /moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/communities/arm.arm-leiden.communities.freq754.tsv (checked identical to the 754-seed partition of arm-leiden.seeds.tsv).
Labels: C3 = 3q, 11p, 15q, 19p and C8 = 7p, 9q, 16q. The other 13 communities keep their arms and labels.
Every result below was first rerun with the current partition, and each reproduced the number now in the paper.

## Arm-type composition (paper Results, Methods; scripts/cladistics/peerq3_arm_type_asymmetry.py --assign, 20,000 permutations)

| | current | freq754 |
|---|---|---|
| same-type within-community pairs, all communities | 41 of 58 (71%), p = 0.0050 | 38 of 52 (73%), p = 0.0029 |
| same without C7, C6, C14, C15 | 14 of 31 (45%), p = 0.67 | 11 of 25 (44%), p = 0.71 |

The conclusion does not change.

## Exchange regimes (Extended Data Table community_tiers, Fig. 5a; same computation as figure_fig5_concerted.py panel a, hprc_het_final.json)

| | current | freq754 |
|---|---|---|
| C3 internal/allelic ratio | 3.53 (3q, 7p, 9q, 11p, 16q, 19p, 15 pairs) | 3.63 (3q, 11p, 15q, 19p, 6 pairs) |
| C8 | single arm, not in the table | 3.71 (7p, 9q, 16q, 3 pairs) |
| C3 outside ratio | 6.79 | 7.09 |
| C8 outside ratio | | 7.56 |

All other rows are identical. Both halves stay in the cohesive tier with C1 (3.26) and C11 (3.44), so the cohesive range becomes 3.3 to 3.7.
