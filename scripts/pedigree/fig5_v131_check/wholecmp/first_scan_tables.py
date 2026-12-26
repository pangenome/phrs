#!/usr/bin/env python3
"""Tables of the two tests of the first scan: windows shifted (shift_windows.sbatch) and planted exchanges (main_implant.sbatch).
usage: first_scan_tables.py runs DIR OUT_DIR     DIR/main_shift/T.SHIFT/*runs.tsv -> OUT_DIR/T.sSHIFT.runs.tsv, coordinates of the child without the
                                                 added bases (input of runs_direct_check.sbatch, names T.sSHIFT)
       first_scan_tables.py tables DIR OUT_DIR   DIR/main_shift/direct*.tsv (runs_direct_check.py), DIR/main_implants{,_ends}/T.LENGTH.nN.s1/
                                                 -> first_scan.shifted_runs.tsv, first_scan.implants.tsv, first_scan.implant_runs.tsv"""
import csv, glob, sys
mode, D, O = sys.argv[1:]; S = (500, 1000, 1500); TR = ("mat", "pat", "kid")
def rd(p): f = glob.glob(p); assert len(f) == 1, (p, f); return list(csv.DictReader(open(f[0]), delimiter="\t"))
def wr(n, H, R):
    with open(f"{O}/{n}", "w") as o: print(*H, sep="\t", file=o); [print(*r, sep="\t", file=o) for r in R]
    print(n, len(R), "rows", file=sys.stderr)
if mode == "runs":
    for t in TR:
        for s in S:
            R = rd(f"{D}/main_shift/{t}.{s}/*runs.tsv")
            for r in R: r["query_start"], r["query_end"] = max(0, int(r["query_start"]) - s), int(r["query_end"]) - s
            wr(f"{t}.s{s}.runs.tsv", list(R[0]), [r.values() for r in R])
else:
    C = [r for f in sorted(glob.glob(f"{D}/main_shift/direct*.tsv")) for r in csv.DictReader(open(f), delimiter="\t") if ".s" in r["transmission"]]; H = [k for k in C[0] if k != "transmission"]
    wr("first_scan.shifted_runs.tsv", ["transmission", "shift_bp"] + H, sorted([(t := r["transmission"].split(".s"))[0], int(t[1])] + [r[k] for k in H] for r in C))
    T, R = [], []
    for name, folder in (("acrocentric", "main_implants"), ("other", "main_implants_ends")):
        for t in TR:
            for l in (10000, 20000, 40000):
                p = f"{D}/{folder}/{t}.{l}.n80.s1/"
                T += [(name, t, l, *(x[k] for k in ("chrom", "start", "end", "donor", "length_change"))) for x in rd(p + "truth.tsv")]
                R += [(name, t, l, *(x[k] for k in ("query_chrom", "query_start", "query_end", "target_chrom"))) for x in rd(p + "*runs.tsv")]
    wr("first_scan.implants.tsv", ["arms", "transmission", "length", "chrom", "start", "end", "donor", "length_change"], T)
    wr("first_scan.implant_runs.tsv", ["arms", "transmission", "length", "query_chrom", "query_start", "query_end", "donor_chrom"], R)
