#!/usr/bin/env python3
"""Merqury-style check per cluster of differences: Illumina k-mers (k=21) missing in the old vs the new sequence.

usage: cluster_kmers.py D VERSION SAMPLE CLUSTERS_TSV WORK OUT_TSV
Per cluster of SAMPLE: old = released [rel_start - 20, rel_end + 20) of norm_VERSION, new = the same with the cluster replaced
by cor_seq (every 21-mer that touches a changed base, nothing else). meryl-lookup -existence against
short/meryl/SAMPLE.k21.meryl (the merqury database, own Illumina reads). missing = k-mers absent from the reads (merqury
error k-mers). kmer_call: new when missing_new < missing_old, old when missing_old < missing_new, else same.
out: key, kmers_old, missing_old, kmers_new, missing_new, kmer_call. Log on stderr.
"""
import os, subprocess, sys, time
D, V, SM, CL, W, OUT = sys.argv[1:7]
S = "/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools"; ML = "/gnu/store/8zwv41mb9sgb08652jfn9s4h697550v9-meryl-1.4.1/bin/meryl-lookup"
def log(m): print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S%z')}] {m}", file=sys.stderr, flush=True)
def run(c): return subprocess.run(c, capture_output=True, text=True, check=True).stdout
rows = [l.rstrip("\n").split("\t") for l in open(CL)]; h = rows[0]; rows = [dict(zip(h, r)) for r in rows[1:] if r[0] == V and r[2] == SM]
log(f"start {SM} {V} on {os.uname()[1]}: {len(rows)} clusters"); os.makedirs(W, exist_ok=False); keys = []
with open(f"{W}/s.fa", "w") as f:
    for r in rows:
        ref = f"{D}/norm_{V}/{SM}#{r['haplotype']}.fa.gz"; c = r["contig"]; a, e = int(r["rel_start"]), int(r["rel_end"])
        L = int([l.split("\t")[1] for l in open(ref + ".fai") if l.split("\t")[0] == c][0]); ws, we = max(0, a - 20), min(L, e + 20)
        old = "".join(run([S, "faidx", ref, f"{c}:{ws + 1}-{we}"]).split("\n")[1:]); new = old[:a - ws] + r["cor_seq"] + old[e - ws:]
        k = f"{V}|{r['change_id']}|{c}|c{r['cluster']}"; keys.append(k); f.write(f">{len(keys) - 1}_old\n{old}\n>{len(keys) - 1}_new\n{new}\n")
run([ML, "-existence", "-sequence", f"{W}/s.fa", "-mers", f"{D}/short/meryl/{SM}.k21.meryl", "-output", f"{W}/o.txt"])
res = {}
for l in open(f"{W}/o.txt"):
    x = l.rstrip("\n").split("\t"); res[x[0]] = (int(x[1]), int(x[1]) - int(x[3]))
if len(res) != 2 * len(keys): sys.exit(f"ERROR meryl-lookup returned {len(res)} sequences, expected {2 * len(keys)}")
with open(OUT, "w") as o:
    o.write("key\tkmers_old\tmissing_old\tkmers_new\tmissing_new\tkmer_call\n")
    for i, k in enumerate(keys):
        (ko, mo), (kn, mn) = res[f"{i}_old"], res[f"{i}_new"]; c = "new" if mn < mo else "old" if mo < mn else "same"
        o.write(f"{k}\t{ko}\t{mo}\t{kn}\t{mn}\t{c}\n")
log(f"end: {sum(1 for i in range(len(keys)) if res[f'{i}_new'][1] < res[f'{i}_old'][1])} new better, {sum(1 for i in range(len(keys)) if res[f'{i}_new'][1] > res[f'{i}_old'][1])} old better")
for x in os.listdir(W): os.remove(f"{W}/{x}")
os.rmdir(W)
