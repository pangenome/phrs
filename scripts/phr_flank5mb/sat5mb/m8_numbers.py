# Letter R1-M8 numbers from a 5 Mb calls.tsv: per group (acrocentric p, Xp/Yp, other) count, median, per-arm medians, PHRs reaching 5 Mb, and with FAI those whose region ends within 5 kb of the flank end.
# usage: python3 m8_numbers.py CALLS_TSV [FLANK_FAI]
import sys, statistics as st
rows = [l.rstrip("\n").split("\t") for l in open(sys.argv[1])][1:]
acro = {"chr13", "chr14", "chr15", "chr21", "chr22"}
g = {}
for r in rows:
    arm = r[0].rsplit("_", 2)[-2] + "_" + r[0].rsplit("_", 1)[-1]; c = arm.split("_")[0]
    L = 0 if r[3] == "." else int(r[4]) - int(r[3])
    grp = "acro_p" if (c in acro and arm.endswith("parm")) else ("XY_p" if arm in ("chrX_parm", "chrY_parm") else "other")
    g.setdefault(grp, []).append((arm, L))
for k, v in g.items():
    Ls = [x[1] for x in v]; print(k, "n", len(v), "median Mb", st.median(Ls) / 1e6, "reach 5 Mb", sum(x >= 5_000_000 for x in Ls), "min-max Mb", min(Ls) / 1e6, max(Ls) / 1e6)
    if k != "XY_p":
        for a in sorted({x[0] for x in v}):
            La = [x[1] for x in v if x[0] == a]; print("  ", a, len(La), "median Mb", st.median(La) / 1e6, "reach 5 Mb", sum(x >= 5_000_000 for x in La))
if len(sys.argv) > 2:
    fl = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(sys.argv[2])}
    for grp in ("acro_p", "XY_p", "other"):
        n = e = 0
        for r in rows:
            arm = r[0].rsplit("_", 2)[-2] + "_" + r[0].rsplit("_", 1)[-1]; c = arm.split("_")[0]
            gg = "acro_p" if (c in acro and arm.endswith("parm")) else ("XY_p" if arm in ("chrX_parm", "chrY_parm") else "other")
            if gg != grp: continue
            n += 1; e += (r[3] != "." and int(r[4]) >= min(5_000_000, fl[r[0]]) - 5000)
        print(grp, "reach the flank end (5 Mb or the contig end, within one 5 kb window)", e, "of", n)
