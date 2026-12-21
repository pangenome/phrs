"""Per-flank table of the 29 bp TERRA promoter unit, joined with the 0-2 kb CpG island call.
usage: make_table.py unit29.tsv tandem29.tsv composition.tsv > terra_promoter_unit.tsv"""
import csv, sys
D = 7  # mismatches allowed in 29 bases: the largest limit at which the shuffled unit has no match in the first 2 kb of any flank
isl = {f[0]: f[5] for f in (l.split("\t") for l in open(sys.argv[3])) if f[2] == "0-2"}
t = {r["target"]: r for r in csv.DictReader(open(sys.argv[2]), delimiter="\t")}
print("window", "island_0_2kb", "units_2kb", "shuffled_units_2kb", "longest_tandem_run", sep="\t")
for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    w, u = r["target"].rsplit(":", 1)[0], r[f"unit_d{D}_2kb"]
    if t[r["target"]][f"n{D}"] != u: sys.exit(f"{w}: the two programs count {u} and {t[r['target']][f'n{D}']} units")
    print(w, isl[w], u, r[f"shuf_d{D}_2kb"], t[r["target"]][f"run{D}"], sep="\t")
