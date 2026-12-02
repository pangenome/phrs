# PHRs and communities: paper (alignments) vs mash (alignment-free), at 500 kb and 5 Mb

Andrea, 2026-12-02. Status of the PHR recall checks. All numbers are on the cluster outputs listed at the end.

## 1. Paper, 500 kb, alignments

How we call PHRs:

1. We take 500 kb inward from each telomere (18,826 flanks).
2. wfmash aligns all flanks against all at 95% identity.
3. A 5 kb window is shared when it has at least 5 alignments from each of at least 2 chromosomes (its own counts as one).
4. We walk from the telomere and stop after 4 consecutive failed windows.

Result: 15,668 PHRs on 41 of 48 arms. Without the 28 wrong joins: 15,646 PHRs, still 41 arms.

Communities: pggb builds a graph of all PHRs, the distance between two PHRs is 1 minus the Jaccard of shared graph nodes, and Leiden gives 15 arm-level and 50 sequence-level communities. In the seed study on the clean set, the paper partition comes out in 212 of 1,000 seeds. Partition A comes out in 783 seeds and splits C3 into {3q, 11p, 15q, 19p} + {7p, 9q, 16q}.

Correction for Methods (done in `submission/paper.tex`): the caller keeps failed windows that are followed by a passing window before the fourth consecutive failure. So 2,136 PHRs bridge internal gaps of 5-15 kb and 44 begin with 5 or 10 kb that failed. The old text said every window passed.

### Xp and DXYS20

In 21 Xp flanks the paper PHR stops at 15-45 kb, while PAR1 is shared with Y far beyond that.

- The repeat is the 61 bp minisatellite DXYS20 (Page et al. 1987, [doi:10.1016/0888-7543(87)90051-6](https://doi.org/10.1016/0888-7543(87)90051-6)). In CHM13 it is chrX:18,504-65,029 (TRF, period 61, 763 copies). In our 327 Xp flanks the array is 1-107 kb long.
- The paper stops within 50 kb in 1 of 80 flanks with an array under 15 kb, 2 of 87 at 45-60 kb, 12 of 39 at 60-80 kb and 5 of 10 at 80 kb or more. The stop falls where the array begins.
- Cause: the default wfmash minimizer frequency filter (`-F 0.0002`) drops the array's minimizers, so no mapping starts there. On HG03139#2 Xp, the paper parameters give 0 X/Y partners in every window at 20-70 kb, also with `-m`, `-n 5` or `-c 20k`. With `-F 0.01` or `-F 1` we get 13-20 X and 3-6 Y partners per window.
- Test on the full data: we reran wfmash with `-F 0.01` for the 419 X and Y p-arm targets (the rerun with the paper parameters reproduces the original PAF exactly) and ran the paper caller again. 26 of 18,827 flanks change, all X/Y p: 22 Xp and 3 Yp get longer, 1 Xp gets 5 kb shorter. Xp PHRs within 50 kb go from 22 to 1. No other arm changes, partner sets do not change, and the PHR count stays the same.
- Only Xp is affected. Windows with no chromosome at 5 or more alignments are 343 of 521,461 scanned (0.07%). They are 5.7% of the Xp tandem windows, but 0% of the large arrays of 4q/10q (D4Z4) and of the acrocentric p arms.

Figure: `paper_prep/_brainstorming/kmer_arm/xp_tandem/xp_dxys20.pdf`.

## 2. Paper method at 5 Mb, alignments

Same caller on the 5 Mb all-vs-all (clean set, 18,799 flanks): 15,647 PHRs (15,646 at 500 kb), still 41 arms. Within the first 500 kb the PHR length is the same in 18,061 of 18,799 flanks (96%).

The 1,084 PHRs that reached the 500 kb edge were truncated:

| Arms | Flanks | Length at 5 Mb (median) |
|---|---|---|
| acrocentric p (13p, 14p, 15p, 21p, 22p) | 716 | 3.2-4.8 Mb; 389 still reach the 5 Mb edge |
| Xp, Yp | 364 | 2.44 Mb, about the end of PAR1 (2.39 Mb in CHM13) |
| 1p, 3q, 4q, Xq | 4 | 0.50-0.61 Mb |

Of the 1,084: 1,067 are at least 1 Mb, 940 at least 2 Mb, 468 at least 3 Mb.

Communities with pggb on the 5 Mb PHRs (5.36 Gb, vs 2.25 Gb at 500 kb): running on octopus02 (job 2926145), several days.

## 3. Mash, 500 kb

PHR call, all-vs-all, with the paper rule: each needed 5 kb window against every 5 kb window of all 18,827 flanks, mash distance up to 0.05 (k 21, sketch 1,000), shared when at least 2 chromosomes have at least 5 flanks with such a window, stop after 4 failures. Only the query flank itself is skipped.

| | Paper PHR | Paper no PHR |
|---|---|---|
| Mash PHR | 15,668 (every paper PHR) | 414 |
| Mash no PHR | 0 | 2,745 |

- Same start and end in 12,634 of 15,668 flanks (81%), within 5 kb in 14,752 (94%), within 50 kb in 15,600 (99.6%).
- Same partner chromosomes in 10,809 (69%), Jaccard of partner sets at least 0.8 in 14,108 (90%).
- Arms with at least 5 PHRs: 42, the paper's 41 plus 8q.
- Mash-only PHRs: 8q 371 (only the first 5-10 kb, similar to 9q at the threshold), 20q 22, 6p 16 (5 kb each), and NA18982#1 18q at 500 kb, the known wrong join that the paper excludes by hand.
- Where the two calls differ by a window, it is mostly copies at 95-97% identity: the alignments pass 95%, while mash, which also counts indels, puts them just above 0.05.

Communities: the paper's 15,668 PHRs with the mash distance instead of pggb, then the paper's Leiden commands.

- Sequence pairs: Spearman 0.88 with the pggb distances.
- Arm matrix: Spearman 0.89 (Mantel p = 1e-4).
- Arm Leiden: 16 communities (986 of 1,000 seeds give the same), ARI 0.70 with the paper.
- Sequence Leiden: 47 communities (paper 50).

## 4. Mash, 5 Mb

PHR call with mash at 5 Mb: not done. A real all-vs-all at 5 Mb compares each window with about 18.8 million windows, about 90,000 core-hours at the measured speed (87,000 pairs per thread-second).

Communities: the 15,647 PHRs of the 5 Mb alignment call (section 2) with the mash distance, then the paper's Leiden commands.

- Arm matrix vs the paper's 500 kb matrix: Spearman 0.88 (Mantel p = 1e-4).
- Arm Leiden: 18 communities (988 of 1,000 seeds), ARI 0.77 with the paper.
- Sequence Leiden: 50 communities.

## Arm communities side by side

| Paper (pggb, 500 kb) | Mash, 500 kb | Mash, 5 Mb |
|---|---|---|
| 4q/10q (DUX4) | same | same |
| 10p/18p | same | same |
| 7q/12q | same | same |
| {6p, 9p, 12p, 20q} | same | same |
| OR4F {1p, 5q, 6q, 8p} | same | same |
| 16p, 17p, PAR1, PAR2 | same | same |
| acrocentric p | + 4p | same |
| 4p alone | with acrocentric p | alone |
| C3 {3q, 7p, 9q, 11p, 16q, 19p}, 15q alone | {3q, 11p, 15q, 19p} + {7p, 9q, 16q, 20p} | {3q, 11p, 15q, 19p} + {7p, 9q, 16q} = partition A |
| C6 {1q, 13q, 17q, 19q, 21q, 22q} | {1q, 19q, 21q, 22q}, 13q, 17q | as mash 500 kb |
| {2q, 20p} | 2q alone, 20p with C3b | 2q and 20p alone |

## Summary

- Alignment-free mash finds the same PHRs, on the same 41 arms (plus 5-10 kb on 8q), with the same partners in most flanks.
- The main communities are the same with and without alignments, at 500 kb and 5 Mb.
- The differences are always the paper's C3 and C6. Mash splits C3 exactly as partition A.
- At 5 Mb the acrocentric p PHRs are 3-5 Mb long and the Xp/Yp PHRs end at the PAR1 boundary.
- The only alignment artefact we found is the Xp DXYS20 array (wfmash minimizer filter, 21 flanks, no other arm).

Not yet done: mash communities on the mash-called PHRs (we used the alignment-called PHR sequences); the exact pggb communities at 5 Mb (running).

## Files

- Mash all-vs-all call: `/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/kall/run/call.{tsv,diff.tsv,arms.tsv}`; scripts `scripts/phr-detection/kmer_arm/kmerall_*`, `kmer_reduce_all.py`, `kmer_phr_call.py`.
- Mash communities: `/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/comm_paperphr/` (500 kb) and `comm_phr5mb/` (5 Mb); arm tables in `paper_prep/_brainstorming/kmer_arm/comm_paperphr/` and `comm_phr5mb/`.
- 5 Mb alignment call: `/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/check/out/w5mball.f773342.calls.tsv`, comparison `w5mball.vs_w500clean.tsv`.
- wfmash `-F 0.01` test: `/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/check/out/w500xpF001.*`, `scripts/phr-detection/kmer_arm/wfmash_xp_test.sbatch`.
- Xp DXYS20 figure and tables: `paper_prep/_brainstorming/kmer_arm/xp_tandem/`.
