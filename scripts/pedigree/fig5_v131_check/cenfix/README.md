# cenfix: pedigree scan v1.3.2 with each assembly's own centromere

Problem: the scan's depth filter (`filter_query_windows_by_paf_depth.py`, step 6 of `fig5_similarity_s.sbatch`) dropped 2 kb query windows that overlap the CHM13 "Centromere" rows of `chm13-annotations.bed`, matched by chromosome name. Each transmitted haplotype lost 48,332 windows at CHM13 positions, e.g. PAN027 paternal chr13 13.94-17.57 Mb while its active HOR array is at 9.54-10.54 Mb.

Fix: `cen_mask.py` builds the mask in the query's own coordinates from the release cenSat annotation lifted to v1.3.2 (`annot_v132`): the block of non-ct, non-rDNA cenSat rows, merged across gaps under 10 kb, that overlaps the active-HOR span. On CHM13 this rule covers 41,334 of the 48,332 mask windows with 188 extra (`masks/chm13_rule_fit.tsv`); the active HOR alone covers 33,543. Per query and chromosome, windows dropped before and after: `masks/cen_windows.tsv`.

Runs (octopus, root `washu_v131/v132/cenfix`, jobs in `jobs.tsv`): `cenfix_submit.sh` runs steps 6-7 (`cenfix_sim.sbatch`, same commands and parameters, on the existing 18:18 PAFs) twice per transmission, with the CHM13 mask (`repro/`) and with the own mask (`own/`), then the unchanged `p1_post.sbatch main` in each root.

Results:
- `repro/`: BED, depth report, depth summary and skip table byte-identical to `v132/n18`; class winners identical after sorting (`repro_class_winners_sorted_md5.txt`, row order differs); runs and statistics byte-identical.
- `own/`: windows dropped as centromeric 43,496 / 41,181 / 42,870 (pat / mat / kid), scored windows 193,134 / 188,690 / 186,572 (was 188,177 / 183,508 / 179,908); runs tables, `stats/pedigree_runs.*` and `paper_numbers.tsv` byte-identical to v1.3.2 (`runs_compare.log`).
- `margins/`: `margins/margins.py` (env `MARGINS_V132_PREFIX=cenfix/own/`) on the own-mask tables; no window or item margin value changes, only counts and percentiles.

Second round (`cenfix_submit2.sh`, `cenfix_runs.sbatch`, jobs in `jobs2.tsv`): released v1.3.1 paternal scan (own mask `masks/rel131pat.own_cen.bed` from `annot_v131b`) and the two permuted parent-child pairs (same PAN027 queries, so `masks/pat.own_cen.bed` and `masks/mat.own_cen.bed`), roots `rel131_{repro,own}` and `perm_{repro,own}`.
- Old mask: BED, depth report, depth summary, skip table and runs byte-identical; class winners identical after sorting (`repro2_class_winners_sorted_md5.txt`).
- Own mask: 13 runs lost, all inside the own mask and the active HOR, none gained, no identity change (`runs_compare2.*`, written by `compare_runs_cenfix.py`, which also writes `runs_compare.*` of the first round); `margins2/` = margins with both own-mask scans (released chr9q tract 0.3944 -> 0.3520 percentile); `ed6/` = ED6c panel with the own-mask v1.3.2 class winners.
