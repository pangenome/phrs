# Compare two 5 Mb PHR calls (calls.tsv) per sequence: length same/longer/shorter, arms_involved, per arm, median length, PHRs reaching 5 Mb.
# usage: python3 compare_calls_noF_F001.py NOF_CALLS F001_CALLS
import sys, statistics as st
def rd(p):
    d = {}
    for i, l in enumerate(open(p)):
        if i == 0: continue
        f = l.rstrip("\n").split("\t")
        d[f[0]] = (f[1], f[2], f[3], f[4], f[5], f[6])
    return d
a = rd(sys.argv[1]); b = rd(sys.argv[2])
print("noF", len(a), "F001", len(b), "common", len(set(a) & set(b)), "only noF", len(set(a) - set(b)), "only F001", len(set(b) - set(a)))
L = lambda r: 0 if r[2] == "." else int(r[3]) - int(r[2])
same = longer = shorter = 0; dl = []; arms_changed = 0; byarm = {}
for k in sorted(set(a) & set(b)):
    x, y = L(a[k]), L(b[k]); arm = k.rsplit("_", 2)[-2] + "_" + k.rsplit("_", 1)[-1]
    if y == x: same += 1
    elif y > x: longer += 1
    else: shorter += 1
    if y != x: dl.append(y - x); byarm.setdefault(arm, [0, 0]); byarm[arm][0 if y > x else 1] += 1
    if a[k][5] != b[k][5]: arms_changed += 1
print("length same", same, "longer", longer, "shorter", shorter, "arms_involved differ", arms_changed)
if dl: print("length change kb: median", st.median(dl) / 1000, "min", min(dl) / 1000, "max", max(dl) / 1000)
for k, v in sorted(byarm.items(), key=lambda t: -sum(t[1])): print(" ", k, "longer", v[0], "shorter", v[1])
for nm, d in (("noF", a), ("F001", b)):
    ls = [L(r) for r in d.values()]; print(nm, "median length Mb", st.median(ls) / 1e6, "reach 5 Mb", sum(1 for v in ls if v >= 5_000_000), "of", len(ls))
