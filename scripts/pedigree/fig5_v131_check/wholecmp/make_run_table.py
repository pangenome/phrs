#!/usr/bin/env python3
"""Run table of Extended Data Fig. 7: every run that the 10:10 whole-chromosome scan calls between non-homologous chromosomes, with the direct comparison to the parent's own chromosome and the second scan.
usage (repo root): python3 scripts/pedigree/fig5_v131_check/wholecmp/make_run_table.py
in (data/audit_sources/pedigree/): own_pedigree_runs.runs.tsv (pedigree_run_stats.py), runs_direct_check.tsv (runs_direct_check.py), direct_scan.runs.tsv (direct_tables.py)
out: submission/supporting_material/Fig5_pedigree_runs.tsv (columns in submission/supporting_material/README.md)"""
import collections, csv
D = "data/audit_sources/pedigree/"; OUT = "submission/supporting_material/Fig5_pedigree_runs.tsv"; TR = {"pat": "PAN011_to_PAN027", "mat": "PAN010_to_PAN027", "kid": "PAN027_to_PAN028"}
rd = lambda f: list(csv.DictReader(open(D + f), delimiter="\t"))
chk = {(r["transmission"], r["query_chrom"], r["query_start"], r["query_end"]): r for r in rd("runs_direct_check.tsv")}; ds = rd("direct_scan.runs.tsv"); K = collections.Counter()
A = ["run_id", "category", "query", "donor", "bp", "query_arm", "donor_arm", "mean_same_identity", "mean_inter_identity"]; B = ["whole_run_exact", "windows", "windows_exact", "own_exact_bp", "own_differences", "donor_differences", "verdict"]
Q = ["kmers_query", "kmers_query_expected", "kmers_donor", "kmers_donor_expected"]
with open(OUT, "w") as f:
    print("transmission", *A, *B, "direct_scan", *Q, sep="\t", file=f)
    for r in rd("own_pedigree_runs.runs.tsv"):
        c, x = r["query"].split("#")[-1].split(":"); s, e = x.split("-"); k = chk.pop((r["transmission"], c, s, e))
        d = int(any(y["transmission"] == r["transmission"] and y["chrom"] == c and int(y["start"]) < int(e) and int(y["end"]) > int(s) for y in ds)); K[r["transmission"], k["verdict"], d] += 1
        print(TR[r["transmission"]], *(r[a] for a in A), *(k[b] for b in B), d, *(r[q] for q in Q), sep="\t", file=f)
assert not chk, chk
print("runs by transmission, verdict of the direct comparison, found by the second scan", dict(K), "->", OUT)
