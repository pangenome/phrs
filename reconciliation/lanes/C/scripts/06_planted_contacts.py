#!/usr/bin/env python3
"""Independent recomputation of the planted-contact accuracy / margin tables from the genome_split .wgh.tsv
check tables and the planted truth (Hi-C read names; Pore-C/CiFi truth tables).
Outputs:
  tables/planted_recomputed.tsv
  tables/planted_denominators.tsv
  tables/planted_margin_distribution.tsv
"""
import collections, csv, sys
import numpy as np

SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
OUT = "/home/erikg/phrs/reconciliation/lanes/C/tables"
arm = lambda e: e.replace("_MATERNAL", "").replace("_PATERNAL", "")

def load_domains(g):
    d = collections.defaultdict(list)
    for x in csv.DictReader(open(f"{SIM}/{g.lower()}_null.domains.tsv"), delimiter="\t"):
        for k in ("phr", "flank"):
            d[x["chrom"]].append((int(x[k + "_start"]), int(x[k + "_end"]), x["end"]))
    return d
DOM = {"HG002": load_domains("HG002"), "CHM13": load_domains("CHM13")}
def end_of(g, c, p):
    for s, e, nm in DOM[g].get(c, []):
        if s <= p < e: return nm
    return None

specs = [
    ("Hi-C HG002", "hg002hictrue36", "HG002", "Hi-C", None, 42885, 213),
    ("Hi-C CHM13", "chm13true36", "CHM13", "Hi-C", None, 27520, 104),
    ("Pore-C", "ptrue127", "HG002", "Pore-C", f"{SIM}/realdist/contact_reads/ptrue127.truth.tsv", 42885, 213),
    ("CiFi", "true116", "HG002", "CiFi", f"{SIM}/realdist/contact_reads/true116.truth.tsv", 114360, 213),
]

den_rows = []
recomp = []
margdist = collections.defaultdict(lambda: collections.Counter())
for name, base, gen, tech, truthf, n_planted, n_bg in specs:
    wgh = f"{SIM}/realdist/genome_split/{base}.wgh.tsv"
    rows = list(csv.DictReader(open(wgh), delimiter="\t"))
    TRUTH = None
    if truthf is not None:
        # read r<N> corresponds to truth row N (1-based) = 0-based index N-1
        TRUTH = []
        for x in csv.DictReader(open(truthf), delimiter="\t"):
            mm = [z.split(":") for z in x["monomers"].split(",")]
            tp = None
            if len(mm) == 2 and len({m[0] for m in mm}) == 2:
                ends = [end_of(gen, m[0], sum(map(int, m[1].split("-"))) // 2) for m in mm]
                if None not in ends:
                    tp = tuple(sorted(arm(e) for e in ends))
            TRUTH.append(tp)
    n = collections.Counter()
    for x in rows:
        rd = x["read"]; a, b = arm(x["end_a"]), arm(x["end_b"])
        ed = max(int(x["edits_a"]), int(x["edits_b"])); ex = int(x["extra_edits"]) if x["extra_edits"] != "NA" else -1
        if truthf is None:
            t = rd.split(":")
            if len(t) == 7 and t[1] != t[4]:
                e1 = end_of(gen, t[1], int(t[2])); e2 = end_of(gen, t[4], int(t[5]))
                tp = tuple(sorted(arm(e) for e in (e1, e2))) if (e1 and e2) else None
            else:
                tp = None
        else:
            try:
                nrow = int(rd.split(":")[0][1:]) - 1
                tp = TRUTH[nrow] if 0 <= nrow < len(TRUTH) else None
            except Exception:
                tp = None
        true = tp is not None and tuple(sorted((a, b))) == tp
        n["contacts"] += 1
        if ed <= 10:
            n["ed10"] += 1; n["ed10_true" if true else "ed10_false"] += 1
            if ex >= 3:
                n["ed10_ex3"] += 1; n["ed10_ex3_true" if true else "ed10_ex3_false"] += 1
                oa, ob = x.get("other_a", "NA"), x.get("other_b", "NA")
                if oa not in ("NA", "", None) and ob not in ("NA", "", None):
                    n["other_present"] += 1
                    n["other_present_true" if true else "other_present_false"] += 1
                    m = min(int(oa), int(ob))
                    margdist[(name, "true" if true else "false")][m] += 1
        n["extra_ge3_all"] += ex >= 3
        n["other_present_all"] += x.get("other_a", "NA") not in ("NA", "", None)
    den_rows.append(dict(set=name, tech=tech, genome=gen, contacts=n["contacts"], planted_trans=n_planted,
                         background_pairs=n_bg, total_simulated=n_planted + n_bg,
                         contact_fraction_of_planted=n["contacts"] / n_planted,
                         ed10=n["ed10"], ed10_true=n["ed10_true"], ed10_false=n["ed10_false"],
                         ed10_extra_ge3=n["ed10_ex3"], ed10_extra_ge3_true=n["ed10_ex3_true"],
                         ed10_extra_ge3_false=n["ed10_ex3_false"],
                         other_present=n["other_present"], other_present_true=n["other_present_true"],
                         other_present_false=n["other_present_false"], extra_ge3_all=n["extra_ge3_all"],
                         other_present_all=n["other_present_all"]))
    # recompute margin tables on the C universe (own edits <= 10 & extra_edits >= 3 with other_a/b)
    def kept_counts(m):
        kt = kf = 0
        for x in rows:
            rd = x["read"]; a, b = arm(x["end_a"]), arm(x["end_b"])
            ed = max(int(x["edits_a"]), int(x["edits_b"]))
            if ed > 10: continue
            if x.get("other_a", "NA") in ("NA", "") or x.get("other_b", "NA") in ("NA", ""): continue
            mm = min(int(x["other_a"]), int(x["other_b"]))
            if mm < m: continue
            true = x["_true"] if "_true" in x else None
            yield x, mm
    # annotate truth per row once
    for x in rows:
        rd = x["read"]; a, b = arm(x["end_a"]), arm(x["end_b"])
        if truthf is None:
            t = rd.split(":")
            if len(t) == 7 and t[1] != t[4]:
                e1 = end_of(gen, t[1], int(t[2])); e2 = end_of(gen, t[4], int(t[5]))
                tp = tuple(sorted(arm(e) for e in (e1, e2))) if (e1 and e2) else None
            else: tp = None
        else:
            try:
                nrow = int(rd.split(":")[0][1:]) - 1
                tp = TRUTH[nrow] if 0 <= nrow < len(TRUTH) else None
            except Exception:
                tp = None
        x["_true"] = (tp is not None and tuple(sorted((a, b))) == tp)
        x["_ed"] = max(int(x["edits_a"]), int(x["edits_b"]))
        x["_ex"] = int(x["extra_edits"]) if x["extra_edits"] != "NA" else -1
        if x.get("other_a", "NA") in ("NA", "") or x.get("other_b", "NA") in ("NA", ""): x["_mg"] = -1
        else: x["_mg"] = min(int(x["other_a"]), int(x["other_b"]))
    true_other_total = sum(1 for x in rows if x["_ed"] <= 10 and x["_mg"] >= 0 and x["_true"])
    for m in (0, 1, 2, 3, 9):
        kt = sum(1 for x in rows if x["_ed"] <= 10 and x["_mg"] >= 0 and x["_mg"] >= m and x["_true"])
        kf = sum(1 for x in rows if x["_ed"] <= 10 and x["_mg"] >= 0 and x["_mg"] >= m and not x["_true"])
        acc = kt / (kt + kf) if kt + kf else np.nan
        # cost on the C universe denominator; and on all ed<=10 true contacts
        cost_c = 1 - kt / true_other_total if true_other_total else np.nan
        cost_all = 1 - kt / n["ed10_true"] if n["ed10_true"] else np.nan
        recomp.append(dict(set=name, tech=tech, genome=gen, margin=m, kept_true=kt, kept_false=kf,
                           accuracy=acc, lost_true_share_Cuniverse=cost_c, lost_true_share_all_ed10=cost_all))
    # also extra_edits-based (step4_margin) for comparison
    for m in (0, 1, 2, 3, 9):
        kt = sum(1 for x in rows if x["_ed"] <= 10 and x["_ex"] >= m and x["_true"])
        kf = sum(1 for x in rows if x["_ed"] <= 10 and x["_ex"] >= m and not x["_true"])
        acc = kt / (kt + kf) if kt + kf else np.nan
        cost = 1 - kt / n["ed10_true"] if n["ed10_true"] else np.nan
        recomp.append(dict(set=name + " [extra_edits]", tech=tech, genome=gen, margin=m, kept_true=kt, kept_false=kf,
                           accuracy=acc, lost_true_share_Cuniverse=cost, lost_true_share_all_ed10=cost))

with open(f"{OUT}/planted_denominators.tsv", "w") as o:
    H = list(den_rows[0].keys()); o.write("\t".join(H) + "\n")
    for r in den_rows:
        o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")
with open(f"{OUT}/planted_recomputed.tsv", "w") as o:
    H = list(recomp[0].keys()); o.write("\t".join(H) + "\n")
    for r in recomp:
        o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")
with open(f"{OUT}/planted_margin_distribution.tsv", "w") as o:
    o.write("set\tclass\tmargin\tcount\n")
    for (name, cls), c in sorted(margdist.items()):
        for m in sorted(c): o.write(f"{name}\t{cls}\t{m}\t{c[m]}\n")
print(open(f"{OUT}/planted_denominators.tsv").read())
print(open(f"{OUT}/planted_recomputed.tsv").read())
