#!/usr/bin/env python3
"""Source Data for Extended Data Fig. 4 (allelic, paralogous and community-level divergence): sheets ED4a-ED4d.

Repeats the computations of paper_prep/figures/ed5_paralog_allelic/figure_ed5_paralog_allelic.py on the same inputs:
  --json  cohort run of scripts/ci/hprc_heterolog_divergence.py on the final set (job 2985171,
          /moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/final/divergence/hprc_het.json)
  --k15   arm-level Leiden assignments, 754-seed partition
Divergence is the substitution divergence d_sub, a fraction of aligned bp (0.0015 = 0.15%).
Usage: python3 make_source_data_ed4.py [--json J] [--k15 K] [--out XLSX]
"""
import argparse, csv, json, math, os, datetime, statistics as st, openpyxl

R = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
ap = argparse.ArgumentParser()
ap.add_argument("--json", default="/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/final/divergence/hprc_het.json")
ap.add_argument("--k15", default=f"{R}/data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.freq754.tsv")
ap.add_argument("--out", default=f"{R}/submission/source_data/Source_Data_ED4.xlsx")
a = ap.parse_args()
log = lambda m: print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", flush=True)
log(f"inputs: {a.json}, {a.k15}; output {a.out}")


def pts(h, bpu):
    return [(i / bpu, w) for i, w in enumerate(h) if w]


def ecdf(p):
    tot, run, out = sum(w for _, w in p), 0.0, []
    for x, w in sorted(p):
        run += w; out.append((x, run / tot))
    return out


def med(p):
    tot, run = sum(w for _, w in p), 0.0
    for x, w in sorted(p):
        run += w
        if run >= 0.5 * tot:
            return x
    raise SystemExit("FATAL: empty point set")


d = json.load(open(a.json)); cl = d["summary"]["classes"]
log(f"json: n_files {d['summary']['n_files']}, {len(d['pairs'])} arm pairs, classes {sorted(cl)}")
pairs = [r for r in d["pairs"] if r["arm_a"] != r["arm_b"]]
log(f"pairs: kept {len(pairs)} between different arms, dropped {len(d['pairs']) - len(pairs)} allelic self-pairs")
for r in pairs:
    for k in ("d_sub", "d_median_record", "frac_at_99.5pct", "aligned_bp"):
        r[k] = float(r[k]) if r[k] not in (None, "") else float("nan")
comm = {r["ChromArm"].strip(): r["Community"].strip() for r in csv.DictReader(open(a.k15), delimiter="\t")}
log(f"communities: {len(comm)} arms, {len(set(comm.values()))} communities")
bpu = int(cl["allelic_between_indiv"].get("hist_bins_per_unit", 10000))
alle = pts(cl["allelic_between_indiv"]["hist"], bpu) + pts(cl["allelic_within_indiv"]["hist"], bpu)
intra_rec, inter_rec = pts(cl["paralog_intra_chrom"]["hist"], bpu), pts(cl["paralog_inter_chrom"]["hist"], bpu)
intra = [r for r in pairs if comm.get(r["arm_a"]) and comm.get(r["arm_a"]) == comm.get(r["arm_b"])]
inter = [r for r in pairs if comm.get(r["arm_a"]) and comm.get(r["arm_b"]) and comm[r["arm_a"]] != comm[r["arm_b"]]]
log(f"pairs by community: {len(intra)} within, {len(inter)} between, {len(pairs) - len(intra) - len(inter)} dropped (arm without community)")
base = med(alle)
wb = openpyxl.Workbook(); wb.remove(wb.active)


def sheet(name, header, rows):
    ws = wb.create_sheet(name); ws.append(header)
    for r in rows:
        ws.append(list(r))
    log(f"sheet {name}: {len(rows)} rows")


# a: ECDFs, record-level histograms weighted by aligned bp
A = []
for p, lab in ((alle, "allelic (same arm)"), (intra_rec, "paralog, same chromosome"), (inter_rec, "paralog, different chromosome")):
    A += [(lab, x, y) for x, y in ecdf(p)]
    log(f"ED4a {lab}: {len(p)} histogram bins, median {med(p)*100:.2f}%")
sheet("ED4a", ["class", "substitution divergence d_sub (fraction; 0 not shown on the log axis)", "cumulative fraction of aligned bp"], A)
# b: fold over allelic median
tight = min(r["d_sub"] for r in pairs if r["d_sub"] == r["d_sub"])
B = [("allelic", base, 1.0), ("paralog all (record)", med(inter_rec), med(inter_rec) / base),
     ("paralog in-community (pair)", med([(r["d_median_record"], r["aligned_bp"]) for r in intra]), None),
     ("paralog out-of-community (pair)", med([(r["d_median_record"], r["aligned_bp"]) for r in inter]), None),
     ("tightest pair", tight, tight / base), ("ancient dup families (reference band 100-1000x)", None, 100.0)]
B = [(l, m, f if f is not None else m / base) for l, m, f in B]
sheet("ED4b", ["bar", "median substitution divergence (fraction)", "fold over allelic median"], B)
# c: per-community cohesion, all different-arm pairs
C = []
for c in sorted(set(comm.values()), key=lambda z: int(z[1:])):
    memb = {x for x, v in comm.items() if v == c}
    ia = [r["d_sub"] for r in pairs if r["arm_a"] in memb and r["arm_b"] in memb]
    ob = [r["d_sub"] for r in pairs if (r["arm_a"] in memb) != (r["arm_b"] in memb)]
    if len(ia) >= 3 and len(ob) >= 10:
        C.append((c, st.median(ia) / st.median(ob), len(ia), len(memb), st.median(ia), st.median(ob), ",".join(sorted(memb))))
log(f"ED4c: kept {len(C)} of {len(set(comm.values()))} communities (>= 3 member pairs and >= 10 out-of-community pairs)")
C.sort(key=lambda r: r[1])
sheet("ED4c", ["community (bottom to top)", "within-community / out-of-community divergence (ratio)", "member pairs", "member arms",
               "median d_sub within (fraction)", "median d_sub out (fraction)", "arms"], C)
# d: closest partner on another chromosome (the per-pair scatter was removed from the figure on 2026-12-11)
best = {}
for r in pairs:
    if r["arm_a"].rsplit("_", 1)[0] == r["arm_b"].rsplit("_", 1)[0] or r["d_median_record"] != r["d_median_record"]:
        continue
    for e1, e2 in ((r["arm_a"], r["arm_b"]), (r["arm_b"], r["arm_a"])):
        if e1 not in best or r["d_median_record"] < best[e1][0]:
            best[e1] = (r["d_median_record"], e2)
ends = sorted(best, key=lambda e: best[e][0]); vals = [best[e][0] for e in ends]
sheet("ED4d", ["order (left to right)", "chromosome end", "closest partner on another chromosome", "per-record median divergence (fraction)"],
      [(i + 1, e, best[e][1], best[e][0]) for i, e in enumerate(ends)])
wb.save(a.out); log(f"wrote {a.out}")
log(f"VERIFY a: allelic median {base*100:.2f}% (caption 0.15%), same chromosome {med(intra_rec)*100:.2f}% (caption 0.83%), "
    f"different chromosomes {med(inter_rec)*100:.2f}% (caption 0.89%)")
log(f"VERIFY d: {len(ends)} ends (caption 44), per-end median {st.median(vals)*100:.2f}% (caption 0.54%)")
