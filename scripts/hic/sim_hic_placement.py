"""where the simulated Hi-C reads of the PHRs and of the 100 kb next to them are placed, from eval.reads.tsv of sim_hic_null.py (one row per read side). usage: misall.py OUT_TSV FILE...
rows: file, true window, group of arms, reads, placed on another chromosome (anywhere), placed in the end of another arm, the same of reads by chromosome with the maternal and paternal copy as one"""
import collections, csv, re, sys, time
ACRO = {f"chr{c}_p" for c in (13, 14, 15, 21, 22)}; arm = lambda e: re.sub(r"_(MATERNAL|PATERNAL)", "", e); chrom = lambda c: re.sub(r"_(MATERNAL|PATERNAL)", "", c)
out = open(sys.argv[1], "w"); out.write("file\ttrue_window\tarms\treads\tother_chromosome\tother_arm_end\tother_arm_phr\n"); log = lambda *m: print(time.strftime("[%H:%M:%S]"), *m, flush=True)
for p in sys.argv[2:]:
    n = collections.Counter(); log("read", p)
    for r in csv.DictReader(open(p), delimiter="\t"):
        a = arm(r["true_end"]); w = r["true_window"]; c = a.split("_")[0]
        g = ["all", "acrocentric short arms" if a in ACRO else "X and Y" if c in ("chrX", "chrY") else "other arms"]
        oc = chrom(r["assigned_chrom"]) != c; oe = r["assigned_end"] != "." and arm(r["assigned_end"]) != a; op = oe and r["assigned_window"] == "phr"
        for x in g: n[w, x, "n"] += 1; n[w, x, "c"] += oc; n[w, x, "e"] += oe; n[w, x, "p"] += op
    for w, x in sorted({k[:2] for k in n}):
        t = [n[w, x, k] for k in "ncep"]; out.write("\t".join(map(str, [p.split("/")[-2], w, x, *t])) + "\n"); log(p.split("/")[-2], w, x, t[0], " ".join(f"{100 * v / t[0]:.2f}%" for v in t[1:]))
