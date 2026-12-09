# impg f773342 CIGAR offset audit

## Problem

On 2026-12-08 the 5 Mb PHR call of the 1,110 saturated flanks (job 2973090, `wfmash -F 0.01` PAFs, 1,111 PAF files in one impg index) stopped with `Invalid CIGAR operation: H` in `impg query` (impg 0.4.1 f773342, `src/impg.rs:86`) on the window `HG02391#2#JBHDXK010000043.1:16519-5016518_chr14_parm:1490000-1495000`.

impg stores, for every alignment, the file index and the BGZF virtual offset of its `cg:Z` field, and at query time reads `data_bytes` bytes at that offset (`paf.rs::read_cigar_data`).
We first concluded that `H` was not in the input (`cigar_scan.sbatch`, job 2974352, 0 operations outside `=XIDM`), but that scan kept only the last `cg:Z` field of each line and so missed merged lines (see Result).

The same window on the HG02391 PAF alone (indexed alone) returns 235 lines with exit 0 (`impg_h_repro.sbatch`, job 2974213).

Upstream impg fixed two silent misread defects after f773342 (30 March 2026): ebf243c (11 November 2026, CIGAR offsets shift by one byte per line on CRLF PAFs, and CIGAR validation at index time) and e2621af (9 November 2026, an alignment list in a different order or a subset reads CIGARs from the wrong file).
Neither matches this run as far as we checked: wfmash writes LF, and the caller passes the same list to `impg index`, `impg stats` and `impg query`.
No impg build on octopus has those fixes (41dfff4 is from 7 April 2026).

## Plan

A checked build of f773342 (`impg_f773342_cigar_check.patch`, `build_checked.sbatch`) could not be built on the cluster: the octopus nodes (Debian 10, glibc 2.28) have no c++ and no cmake, a guix-linked build fails because rustc cannot load proc-macros linked to guix glibc, the tux nodes (Debian 12) lack htslib headers and libclang, and the inputs of the f773342 guix derivation are not in the octopus store. The patch is kept for a later build.

We test the defect with the unmodified f773342 binary instead.

1. Reproduce and localise (`repro_full.sbatch`, job 2974651). Rebuild the 1,111 PAFs of 2973090 and query the failing window with one combined index (`-i`, as every PHR call does) and with one index per file (`--index-mode per-file`), then with the combined index on two reduced sets (HG02391 own PAF + `reverse.paf.gz`, and the 1,110 own PAFs alone). A panic with the combined index and none per file places the defect in the combined index.
2. Audit published results. Rerun with `--index-mode per-file` the final 500 kb PHR call (w500final33, 2927016), its variants, the 5 Mb calls and every other analysis that queried a combined impg index, and compare calls and per-window tables line by line with the published ones. Identical outputs mean the combined index did not change them.
3. If any output differs: rerun the affected analyses with the correct mode or a fixed impg, compare old and new outputs and report every changed number.

## Result (2026-12-08)

impg f773342 reads the right bytes; the PAFs are corrupt.
`impg_index_verify` (Rust, `impg_index_verify/`) decodes an IMPGIDX2 index and checks every entry against its PAF record: offset on a `cg:Z` payload start, CIGAR length equal to `data_bytes`, names and coordinates, CIGAR spans equal to the record spans, one forward and one reversed entry per record.
The rebuilt published 500 kb index (w500final33, 18,794 PAFs, `verify_final33.sbatch`, job 2974943) has 0 bad entries of 742,687,014, and the pedigree index (`verify_pedigree_simpat.sbatch`, job 2974822) 0 of 1,406,946.
The 1,110 own PAFs of the 5 Mb run (`verify_own1110.sbatch`, job 2975345) have 18 bad entries of 314,238,788, all with CIGAR spans that differ from the record, in 3 PAFs (HG04199, HG04228 and NA18971 chr14_parm targets), and the query still panics.
In those PAFs a truncated record and the next record share one line (`...14=1X31=HG00639#2#CM088553.1:...`), so the CIGAR parser meets the `H` of `HG00639`.
The merged lines sit at the boundaries of the 16 parts that `flank5mb_wfmash_split.sbatch` writes to node /scratch and concatenates: on tux09 (2026-12-07) /scratch filled, wfmash parts were cut mid-record and wfmash still exited 0.
For the HG04199 target wfmash logged 198,206 mappings and the file has 165,123 (one part logged 10,551 and wrote 230).
The script now checks each part (records equal to the mappings wfmash reports in the part's own stderr, 17 columns per line, final newline) and fails otherwise.
`paf_integrity.sbatch` scans every PAF for lines without 17 columns, lines without exactly one `cg:Z`, a missing final newline and (with `SPAN=1`) CIGAR spans that differ from the coordinates (jobs 2975744 for the 500 kb PAFs, 2975745 for the 5 Mb PAFs).

Scan results (2026-12-08, jobs 2975905 and 2975906): the 18,827 published 500 kb PAFs (372,850,139 records) have 0 problems; of 21,078 5 Mb PAFs, 4 have merged lines (the 3 own PAFs above and the reverse PAF of NA21102#2 chr4_parm), all written on tux09.
`lost_parts_check.sh` finds parts lost whole (no merged line, empty GNU time output): 3 logs, all reverse targets on tux09; two of them failed and were rerun cleanly, the third (NA20806#1 chr7_parm) lost 8 of 68 records silently. The 500 kb logs have no lost part and no log with more mappings than records.
Redone with `flank5mb_wfmash_split_checked.sbatch`: jobs 2975752 (3 own PAFs -> paf_F001_redo), 2976304 and 2976316 (2 reverse PAFs -> paf_rev_F001_redo).

5 Mb call on the fixed set (2026-12-09, `build_fixed_and_call.sh`): impg f773342 (job 2976743) no longer panics, and its `calls.tsv` (1,110 sequences, all with a region) and `per_window.tsv` (765,776 windows) are byte-identical to those of impg 2c123bf with `-d 0 --min-result-identity 0.95` (job 2976744, md5 d1a35fd3 and 975391e7); the caller logs differ only in line order and the scratch path. 2c123bf dropped 1,249,580 index entries that shared an edge with a better one, with no effect on these outputs.
