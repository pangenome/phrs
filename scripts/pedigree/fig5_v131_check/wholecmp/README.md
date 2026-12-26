# wholecmp: the pedigree scan of the paper, on whole chromosomes

Problem: does any stretch of a transmitted chromosome come from a different chromosome of the parent?

Example: the scan calls a run from chr22p of PAN027 (mother) to chr21p of PAN011 (grandfather). The sequence is also on his own chr22p, letter by letter, so she inherited it and the run is not an exchange.

Data are on octopus01 in `/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/wholecmp/` (below `$C`). Every submit line is in `submitted.tsv`.

1. Scan of the paper.
   - Alignments of whole query chromosomes with sweepga and FastGA: `v132/whole_{pat,mat,kid}` (`fig5_align_chunk.sbatch --piece 300000000`).
   - 10:10 mapping filter, own centromere masks, 2 kb windows and runs: `N=10 MODES=whole bash wholecmp_scoring.sh ani`, output `$C/scoring/ani_n10_whole/own/`.
   - Released v1.3.1 paternal scan and the two permuted parent-child pairs: `wholecmp_controls_scoring.sh`, output `$C/scoring/ani_n10_whole_controls/`.
2. Comparison of every run with the inherited copy: `runs_direct_check.py` (exact search of the run on both copies of its own chromosome, then minimap2 to both chromosomes, functions in `runs_exact_match.py`), output `$C/direct/runs_direct_check.tsv` and `runs_direct_check.controls.tsv`.
3. Second scan without FastGA and without a mapping filter: `direct_scan.py` (stretches that differ from the own chromosome), `direct_profile.py` (2 kb windows of these stretches on every chromosome, functions in `walk.py`), `direct_tables.py` (rule of five windows).
4. Sensitivity of the second scan: `direct_implant.sbatch` runs `implant.py` (random stretches of an acrocentric short arm placed on another one, with `ENDS=1 IDIR=implants_ends` stretches of the last 500 kb of the other autosomal arms), the second scan and `implant_eval.py`.
   Sensitivity of the first scan on the same planted children: `main_implant.sbatch` (all steps of the first scan) and `main_implant_eval.py`, output `$C/main_implants` and `$C/main_implants_ends`.
   First scan with the 2 kb windows shifted: `shift_windows.sbatch` (shifts of 0 and 2,000 bp give the runs of the paper), then `runs_direct_check.sbatch`, output `$C/main_shift`. Tables of both tests: `first_scan_tables.py`.
5. Assembly gaps in the rDNA arrays: `rdna_gaps.py`. Satellite annotation under the three runs between an acrocentric short arm and another chromosome: `acro_other_censat.py`. The three runs that are closer to another chromosome, place by place: `last_runs.py`. Reads over the chr21p stretch: `chr21_reads.py`.
6. Run table `submission/supporting_material/Fig5_pedigree_runs.tsv`: `make_run_table.py`. Margins (Methods, Response Figure 2): `margins/`.

The 18:18 scans, the 2 Mb scans and the other sweepga scorings of `wholecmp_submit.sh`, `wholecmp_submit2.sh`, `wholecmp_scoring.sh` and the `*_cover*`, `locus_records` and `long_same_chrom` scripts are the comparisons behind the choice of whole chromosomes and 10:10. The paper does not use them.
