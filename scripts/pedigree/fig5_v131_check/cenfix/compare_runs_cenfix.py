#!/usr/bin/env python3
"""Drawn runs of the pedigree scan: v1.3.2 run (CHM13-coordinate centromere mask) vs reproduction vs own-assembly mask.
usage: [CMP_SETS=a,b] compare_runs_cenfix.py OUT_TSV STATE=DIR ...   (DIR holds T.runs.tsv for T in CMP_SETS, default pat,mat,kid, the plotter's whole_genome_ribbon_runs.tsv)
First STATE is the reference. Class: acrocentric (category acro_acro, query and donor acrocentric), PAR1 (PAR_XY), other (all the rest, e.g. acro_other).
Prints per state, transmission and plotter category: runs and bp; then every run present in one state and absent in another
(key: query chrom, start, end, donor chrom, donor haplotype)."""
import csv, os, sys
from datetime import datetime
ACRO = {"chr13", "chr14", "chr15", "chr21", "chr22"}
def log(*a): print(f"[{datetime.now().astimezone().isoformat(timespec='seconds')}]", *a, flush=True)
OUT = sys.argv[1]; ST = [a.split("=", 1) for a in sys.argv[2:]]; TS = os.environ.get("CMP_SETS", "pat,mat,kid").split(",")
log("start", " ".join(sys.argv[1:]))
R = {}
for st, d in ST:
    for t in TS:
        R[st, t] = {(r["query_chrom"], int(r["query_start"]), int(r["query_end"]), r["target_chrom"], r["donor_haplotype"]): r
                    for r in csv.DictReader(open(f"{d}/{t}.runs.tsv"), delimiter="\t")}
def cls(r):
    if r["category"] == "PAR_XY": return "PAR1"
    if r["category"] == "acro_acro" and r["query_chrom"] in ACRO and r["target_chrom"] in ACRO: return "acrocentric"
    return "other"
rows = []
for st, _ in ST:
    for t in TS:
        n = {}
        for r in R[st, t].values():
            for k in (r["category"], "class:" + cls(r), "all"):
                a = n.setdefault(k, [0, 0]); a[0] += 1; a[1] += int(r["bp"])
        for k in sorted(n): rows.append([st, t, k, n[k][0], n[k][1]]); log(f"{st} {t} {k}: {n[k][0]} runs, {n[k][1]} bp")
ref = ST[0][0]
diff = []
for st, _ in ST[1:]:
    for t in TS:
        a, b = R[ref, t], R[st, t]
        for k in sorted(set(a) - set(b)): diff.append([st, t, "only_in_" + ref, *k, a[k]["category"], a[k]["bp"], a[k]["mean_same_identity"], a[k]["mean_inter_identity"]])
        for k in sorted(set(b) - set(a)): diff.append([st, t, "only_in_" + st, *k, b[k]["category"], b[k]["bp"], b[k]["mean_same_identity"], b[k]["mean_inter_identity"]])
        same = set(a) & set(b); val = sum(a[k]["mean_same_identity"] != b[k]["mean_same_identity"] or a[k]["mean_inter_identity"] != b[k]["mean_inter_identity"] for k in same)
        log(f"{ref} vs {st} {t}: shared {len(same)} (identity values differ in {val}), only {ref} {len(set(a) - set(b))}, only {st} {len(set(b) - set(a))}")
for d in diff: log("  " + " ".join(map(str, d)))
with open(OUT, "w") as f:
    f.write("state\ttransmission\tcategory_or_class\truns\tbp\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
with open(OUT.replace(".tsv", ".diff.tsv"), "w") as f:
    f.write("state\ttransmission\tside\tquery_chrom\tquery_start\tquery_end\tdonor_chrom\tdonor_haplotype\tcategory\tbp\tmean_same_identity\tmean_inter_identity\n"
            + "".join("\t".join(map(str, r)) + "\n" for r in diff))
log("DONE")
