#!/usr/bin/env python3
"""Changes from a g1_final_check raised.tsv -> the cluster table read by inherit_check.py (one row per change).

usage: raised_to_clusters.py SAMTOOLS RAISED_TSV FINAL_DIR OUT_TSV
cor_seq = the corrected sequence of the change, FINAL_DIR/<SAMPLE>#<hap>.fa.gz [final_start, final_end) (0-based, end excluded);
rel_start/rel_end = orig_start/orig_end on the release. differences = NA (not computed here). Log on stderr.
"""
import csv, subprocess, sys
S, RA, FD, OUT = sys.argv[1:5]
def get(fa, c, a, b): return "".join(subprocess.run([S, "faidx", fa, f"{c}:{a + 1}-{b}"], capture_output=True, text=True, check=True).stdout.split("\n")[1:]) if b > a else ""
rows = list(csv.DictReader(open(RA), delimiter="\t"))
with open(OUT, "w") as o:
    o.write("version\tchange_id\tcontig\thaplotype\tsample\tcluster\trel_start\trel_end\tcor_seq\tmain\trepeat_length_only\tdifferences\n")
    for r in rows:
        if "NA" in (r["final_start"], r["final_end"]): sys.exit(f"ERROR {r['change_id']}: no final coordinates")
        s = get(f"{FD}/{r['sample']}#{r['haplotype']}.fa.gz", r["contig"], int(r["final_start"]), int(r["final_end"]))
        if len(s) != int(r["final_bp"]): sys.exit(f"ERROR {r['change_id']}: {len(s)} bp read, final_bp {r['final_bp']}")
        o.write(f"{r['version']}\t{r['change_id']}\t{r['contig']}\t{r['haplotype']}\t{r['sample']}\t1\t{r['orig_start']}\t{r['orig_end']}\t{s}\tyes\tNA\tNA\n")
        print(f"{r['change_id']} {r['contig']}:{r['orig_start']}-{r['orig_end']} -> {len(s)} bp", file=sys.stderr)
print(f"{len(rows)} changes -> {OUT}", file=sys.stderr)
