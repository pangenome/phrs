#!/usr/bin/env python3
"""Select the round-2 diploid target arm-pair cells.

Uses the published satmask/contact_sat_origphr 20-kb sequence-level table,
aggregated to arm pairs exactly as Lane E round 1 did (mean hic_contact_norm over
sequence rows per arm pair), and the published diploid distance matrix.

For each arm pair we report:
  - similarity = 1 - gate distance
  - sat050_orig contact per stage
  - contribution to the arm-level Spearman rho (rank covariance term)
  - mean sim*contact across stages (linear positive association weight)
Targets:
  qq_positive : every q-q arm pair with similarity > 0
  pp_top      : top 8 p-p arm pairs by mean contribution to Spearman rho
                (ties or near-ties resolved by mean sim*contact)
  pq_top      : top 3 p-q arm pairs by mean sim*contact with similarity > 0
Writes tables/r2_target_cells.tsv
"""
import collections, csv, os
import numpy as np
from scipy.stats import rankdata

M = "/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask"
TAB = "tables"
STAGES = ["leptotene", "zygotene", "pachytene", "diplotene"]


def read_dist(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path)]
    arms = rows[0][1:]
    d = {}
    for r in rows[1:]:
        for b, v in zip(arms, r[1:]):
            if v not in ("", "NA", "nan"):
                d[tuple(sorted((r[0], b)))] = float(v)
    return arms, d


def arm_stats(stage, res=20000):
    acc = collections.defaultdict(list)
    f = f"{M}/contact_sat_origphr/mouse_{stage}_phr_{res}bp_seqlevel.tsv"
    for r in csv.DictReader(open(f), delimiter="\t"):
        if r["arm_a"] == r["arm_b"]:
            continue
        k = tuple(sorted((r["arm_a"], r["arm_b"])))
        acc[k].append(r)
    out = {}
    for k, rs in acc.items():
        norms = [float(r["hic_contact_norm"]) for r in rs if r.get("hic_contact_norm")]
        bins = [int(r["hic_bins"]) for r in rs if r.get("hic_bins")]
        out[k] = dict(contact=float(np.mean(norms)) if norms else 0.0,
                      bins=sum(bins), nseq=len(rs))
    return out


def main():
    os.makedirs(TAB, exist_ok=True)
    arms, dist = read_dist(f"{M}/gate/mouse.dist_matrix.tsv")
    per_stage = {st: arm_stats(st) for st in STAGES}
    all_keys = sorted({k for st in STAGES for k in per_stage[st] if k in dist})
    # arm-level table per stage
    rec = {k: dict(arm_a=k[0], arm_b=k[1], pair_kind="".join(sorted((k[0][-1], k[1][-1]))),
                   similarity=round(1 - dist[k], 6)) for k in all_keys}
    contribs = collections.defaultdict(list)
    sim_contact = collections.defaultdict(list)
    for st in STAGES:
        c = per_stage[st]
        ks = [k for k in all_keys if k in c]
        x = np.array([1 - dist[k] for k in ks])
        y = np.array([c[k]["contact"] for k in ks])
        rx = rankdata(x); ry = rankdata(y)
        rxc = rx - rx.mean(); ryc = ry - ry.mean()
        den = np.sqrt((rxc ** 2).sum() * (ryc ** 2).sum())
        for i, k in enumerate(ks):
            rec[k][f"contact_{st}"] = round(c[k]["contact"], 8)
            rec[k][f"bins_{st}"] = c[k]["bins"]
            rec[k][f"nseq_{st}"] = c[k]["nseq"]
            co = float(rxc[i] * ryc[i] / den) if den else 0.0
            rec[k][f"contrib_{st}"] = round(co, 6)
            contribs[k].append(co)
            sim_contact[k].append((1 - dist[k]) * c[k]["contact"])
    for k in all_keys:
        rec[k]["mean_contrib"] = round(float(np.mean(contribs[k])), 6)
        rec[k]["mean_sim_contact"] = round(float(np.mean(sim_contact[k])), 8)
        rec[k]["min_contact"] = round(min(per_stage[st].get(k, {}).get("contact", 0.0) for st in STAGES), 8)
    rows = sorted(rec.values(), key=lambda r: (r["pair_kind"], -r["mean_contrib"]))
    # select targets
    qq_pos = [r for r in rows if r["pair_kind"] == "qq" and r["similarity"] > 0]
    pp = sorted([r for r in rows if r["pair_kind"] == "pp"], key=lambda r: (-r["mean_contrib"], -r["mean_sim_contact"]))
    pq = sorted([r for r in rows if r["pair_kind"] == "pq"], key=lambda r: (-r["mean_sim_contact"], -r["mean_contrib"]))
    pp_top = pp[:8]
    pq_top = [r for r in pq if r["similarity"] > 0][:3]
    selected = {}
    for r in qq_pos:
        selected[tuple(sorted((r["arm_a"], r["arm_b"])))] = "qq_positive"
    for r in pp_top:
        selected[tuple(sorted((r["arm_a"], r["arm_b"])))] = "pp_top"
    for r in pq_top:
        selected[tuple(sorted((r["arm_a"], r["arm_b"])))] = "pq_top"
    for r in rows:
        k = tuple(sorted((r["arm_a"], r["arm_b"])))
        r["selected"] = int(k in selected)
        r["selection_reason"] = selected.get(k, "")
    cols = ["selected", "selection_reason", "arm_a", "arm_b", "pair_kind", "similarity",
            "mean_contrib", "mean_sim_contact", "min_contact"] + \
           [x for st in STAGES for x in (f"contact_{st}", f"bins_{st}", f"nseq_{st}", f"contrib_{st}")]
    with open(f"{TAB}/r2_target_cells.tsv", "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in rows:
            o.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    print("selected targets:", len(selected))
    for r in rows:
        if r["selected"]:
            print(r["selection_reason"], r["arm_a"], r["arm_b"], "sim", r["similarity"],
                  "mean_contrib", r["mean_contrib"], "mean_sim*cont", r["mean_sim_contact"],
                  "lepto_contact", r["contact_leptotene"], "bins", r["bins_leptotene"])
    print("\nnext pp not selected:")
    for r in pp[8:14]:
        print(" ", r["arm_a"], r["arm_b"], r["mean_contrib"], r["mean_sim_contact"])
    print("\nnext pq with sim>0 not selected:")
    for r in [r for r in pq if r["similarity"] > 0][3:8]:
        print(" ", r["arm_a"], r["arm_b"], r["mean_contrib"], r["mean_sim_contact"], r["similarity"])


if __name__ == "__main__":
    main()
