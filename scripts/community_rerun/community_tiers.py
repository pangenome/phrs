#!/usr/bin/env python3
"""Extended Data community-tier table (submission/supporting_material/ED_community_tier_table.tsv) from hprc_het_final.json
and an arm assignment table, with the Fig. 5a definitions: per community, median per-record divergence of inter-chromosomal
member pairs (internal), of inter-chromosomal pairs with one member and one non-member arm (outside), over the median of the
member arms' own allelic divergence. Tier labels are carried over from TIERS_FROM (the published table) by community and
must be given for new communities with --tier C=label.
usage: community_tiers.py HET_JSON ASSIGNMENTS_TSV TIERS_FROM_TSV OUT_TSV [--tier C8='near-allelic, cohesive' ...]"""
import csv, json, statistics as st, sys
het, assign, tiers_from, out = sys.argv[1:5]
extra = dict(a.split("=", 1) for a in sys.argv[6::2]) if len(sys.argv) > 5 else {}
assert all(a == "--tier" for a in sys.argv[5::2]), sys.argv[5:]
pairs = json.load(open(het))["pairs"]
comm = {r["ChromArm"]: r["Community"] for r in csv.DictReader(open(assign), delimiter="\t")}
tier = {r["community"]: r["tier"] for r in csv.DictReader(open(tiers_from), delimiter="\t")}; tier.update(extra)
ale = {p["arm_a"]: float(p["d_median_record"]) for p in pairs if p["arm_a"] == p["arm_b"]}
ch = lambda a: a.rsplit("_", 1)[0]
inter = [p for p in pairs if p["arm_a"] != p["arm_b"] and ch(p["arm_a"]) != ch(p["arm_b"])]
print(f"pairs {len(pairs)}, inter-chromosomal {len(inter)}, arms with allelic {len(ale)}, assigned arms {len(comm)}", file=sys.stderr)
rows = []
for c in sorted(set(comm.values()), key=lambda z: int(z[1:])):
    arms = sorted(a for a, v in comm.items() if v == c)
    ia = [float(p["d_median_record"]) for p in inter if comm.get(p["arm_a"]) == c == comm.get(p["arm_b"])]
    oa = [float(p["d_median_record"]) for p in inter if (comm.get(p["arm_a"]) == c) != (comm.get(p["arm_b"]) == c)]
    al = [ale[a] for a in arms if a in ale]
    if not ia or not al:
        print(f"skip {c} ({','.join(arms)}): {len(ia)} internal pairs, {len(al)} allelic arms", file=sys.stderr); continue
    if c not in tier: sys.exit(f"no tier label for {c}; pass --tier {c}=LABEL")
    m, i, o = st.median(al), st.median(ia), st.median(oa)
    rows.append([c, ",".join(arms), len(arms), len(ia), round(m * 100, 4), round(i * 100, 4), round(i / m, 2),
                 round(o * 100, 4), round(o / m, 2), tier[c], "member arms"])
with open(out, "w") as f:
    f.write("community\tarms\tn_arms\tn_internal_pairs\tmember_allelic_pct\tinternal_paralog_pct\tratio\toutside_paralog_pct\toutside_ratio\ttier\tallelic_from\r\n")  # CRLF as the published table
    for r in rows: f.write("\t".join(str(x) for x in r) + "\r\n")
print(f"wrote {out}: {len(rows)} communities", file=sys.stderr)
