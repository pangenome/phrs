#!/usr/bin/env python3
"""Combine per-map orientation counters and write stage/subset tables.

Reads work/<map>.json from classify_mouse_map.py for the 8 real maps and mousetrue72,
writes:
  tables/orientation_check_s.tsv        exact reproduction of data/audit_sources/contact3d/mouse/s.*.tsv
  tables/orientation_stage_kind.tsv     per stage x pair kind x subset (counts, orientation, cut-site)
  tables/orientation_by_map.tsv         per map x confidence level (all etc.)
  tables/cutdist_thresholds.tsv         cut-site distance sums: counts and same-direction by threshold
  tables/stage_totals.tsv               per stage totals (all contacts)
  tables/mapq_orientation.tsv           per stage x pair kind x MAPQ threshold
"""
import collections, csv, glob, json, os

WORK = "work"
TAB = "tables"
STAGES = ["leptotene", "zygotene", "pachytene", "diplotene"]
MAPS = [f"{s}_rep{r}" for s in STAGES for r in (1, 2)]
KINDS = ["pp", "pq", "qq"]
SUBSETS = ["all", "certain", "strict", "onechrom", "ownbad", "bin50keep", "bin50drop",
           "bin25keep", "bin90keep", "bin50keep_certain", "bin50keep_notsat"]

def load(m):
    return json.load(open(f"{WORK}/{m}.json"))

def write_tsv(path, cols, rows):
    with open(path, "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in rows:
            o.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")

def main():
    os.makedirs(TAB, exist_ok=True)
    data = {m: load(m) for m in MAPS + ["mousetrue72"]}

    # --- exact check against s.*.tsv
    ref = {}
    for f in glob.glob("/home/erikg/phrs/data/audit_sources/contact3d/mouse/s.*.tsv"):
        for r in csv.DictReader(open(f), delimiter="\t"):
            ref[(r["map"], r["contacts_kind"])] = {k: int(v) for k, v in r.items() if k not in ("map", "contacts_kind")}
    refcols = ["contacts", "both_on_the_satellite", "same_strand_of_the_satellite", "within_1_kb_of_cut_sites",
               "within_1_kb,_not_both_on_the_satellite", "same_direction,_within_1_kb,_not_both_on_the_satellite"]
    rows = []
    nbad = 0
    for m in MAPS + ["mousetrue72"]:
        d = data[m]
        for L in ["all", "one chromosome explains it", "certain", "certain, 9 extra edits", "own edits > 10"]:
            key = f"{m}\t{L}"
            if key not in d["summary"]:
                continue
            mine = d["summary"][key]
            rr = ref.get((m, L))
            if rr is None:
                continue
            diffs = [c for c in refcols if int(mine.get(c, -1)) != rr[c]]
            if diffs:
                nbad += 1
            row = {"map": m, "contacts_kind": L}
            for c in refcols:
                row["mine_" + c] = mine.get(c, "")
                row["ref_" + c] = rr[c]
            row["match"] = "yes" if not diffs else "no:" + ",".join(diffs)
            rows.append(row)
    write_tsv(f"{TAB}/orientation_check_s.tsv", ["map", "contacts_kind"] + [f"{p}_{c}" for p in ("mine", "ref") for c in refcols] + ["match"], rows)
    print("s.*.tsv check rows", len(rows), "mismatches", nbad)

    # --- per-map confidence level table
    rows = []
    for m in MAPS + ["mousetrue72"]:
        d = data[m]
        for L in ["all", "one chromosome explains it", "certain", "certain, 9 extra edits", "own edits > 10"]:
            key = f"{m}\t{L}"
            if key not in d["summary"]:
                continue
            c = d["summary"][key]; n = c.get("contacts", 0)
            rows.append({"map": m, "stage": d.get("stage", m), "rep": d.get("rep", 0), "contacts_kind": L,
                         "contacts": n, "both_on_satellite": c.get("both_on_the_satellite", 0),
                         "pc_both_sat": round(100 * c.get("both_on_the_satellite", 0) / n, 3) if n else "",
                         "same_strand_of_satellite": c.get("same_strand_of_the_satellite", 0),
                         "pc_same_strand_of_both_sat": round(100 * c.get("same_strand_of_the_satellite", 0) / c.get("both_on_the_satellite", 1), 4) if c.get("both_on_the_satellite", 0) else "",
                         "same_direction_telomere": c.get("same_direction_telomere", 0),
                         "pc_same_direction": round(100 * c.get("same_direction_telomere", 0) / n, 2) if n else "",
                         "within_1_kb": c.get("within_1_kb_of_cut_sites", 0),
                         "within_1_kb_not_both_sat": c.get("within_1_kb,_not_both_on_the_satellite", 0),
                         "same_dir_within_1_kb_not_both_sat": c.get("same_direction,_within_1_kb,_not_both_on_the_satellite", 0),
                         "pc_same_dir_among_near_not_both": round(100 * c.get("same_direction,_within_1_kb,_not_both_on_the_satellite", 0) / c.get("within_1_kb,_not_both_on_the_satellite", 1), 1) if c.get("within_1_kb,_not_both_on_the_satellite", 0) else "",
                         "within_500": c.get("within_500", 0), "within_2_kb": c.get("within_2_kb", 0)})
    cols = ["map", "stage", "rep", "contacts_kind", "contacts", "both_on_satellite", "pc_both_sat",
            "same_strand_of_satellite", "pc_same_strand_of_both_sat", "same_direction_telomere", "pc_same_direction",
            "within_1_kb", "within_1_kb_not_both_sat", "same_dir_within_1_kb_not_both_sat",
            "pc_same_dir_among_near_not_both", "within_500", "within_2_kb"]
    write_tsv(f"{TAB}/orientation_by_map.tsv", cols, rows)

    # --- stage x kind x subset
    K = collections.defaultdict(collections.Counter)
    for m in MAPS:
        d = data[m]; st = d["stage"]
        for k, v in d["kind_sub"].items():
            _, kd, sub = k.split("\t")
            K[(st, kd, sub)].update(v)
        # also all level from kind? kind_sub all already contains all
    rows = []
    for st in STAGES:
        for kd in KINDS:
            for sub in SUBSETS:
                c = K.get((st, kd, sub), {})
                n = c.get("contacts", 0)
                if not n:
                    continue
                rows.append({"stage": st, "pair_kind": kd, "subset": sub, "contacts": n,
                             "both_on_satellite": c.get("both_sat", 0),
                             "pc_both_sat": round(100 * c.get("both_sat", 0) / n, 2),
                             "same_strand_of_satellite": c.get("same_sat", 0),
                             "pc_same_strand_of_both_sat": round(100 * c.get("same_sat", 0) / c.get("both_sat", 1), 4) if c.get("both_sat", 0) else "",
                             "same_direction_telomere": c.get("same_dir", 0),
                             "pc_same_direction": round(100 * c.get("same_dir", 0) / n, 2),
                             "within_1_kb": c.get("near1k", 0),
                             "within_1_kb_not_both_sat": c.get("near1k_not_both", 0),
                             "pc_near1k_not_both": round(100 * c.get("near1k_not_both", 0) / n, 2),
                             "same_dir_within_1_kb_not_both_sat": c.get("same_dir_near1k_not_both", 0),
                             "pc_same_dir_among_near_not_both": round(100 * c.get("same_dir_near1k_not_both", 0) / c.get("near1k_not_both", 1), 1) if c.get("near1k_not_both", 0) else ""})
    cols = ["stage", "pair_kind", "subset", "contacts", "both_on_satellite", "pc_both_sat",
            "same_strand_of_satellite", "pc_same_strand_of_both_sat", "same_direction_telomere", "pc_same_direction",
            "within_1_kb", "within_1_kb_not_both_sat", "pc_near1k_not_both",
            "same_dir_within_1_kb_not_both_sat", "pc_same_dir_among_near_not_both"]
    write_tsv(f"{TAB}/orientation_stage_kind.tsv", cols, rows)


    # --- kind.tsv check (reference data/audit_sources/contact3d/mouse/kind.tsv)
    refk = []
    for f in sorted(glob.glob("/home/erikg/phrs/data/audit_sources/contact3d/mouse/kind.tsv")):
        for l in open(f):
            t = l.rstrip("\n").split("\t")
            if len(t) == 7:
                refk.append(t)
    Krows = []
    for t in refk:
        st, kd, ck, n_ref, s_ref, pct_ref = t[0], t[2].replace("-", ""), t[3], int(t[4]), int(t[5]), float(t[6])
        c = K.get((st, kd, ck if ck == "all" else "certain"), {})
        n = c.get("contacts", 0); sd = c.get("same_dir", 0)
        Krows.append({"stage": st, "pair_kind": kd, "contacts_kind": ck, "ref_contacts": n_ref, "mine_contacts": n,
                      "ref_same_dir": s_ref, "mine_same_dir": sd,
                      "ref_pct": pct_ref, "mine_pct": round(100 * sd / n, 2) if n else "",
                      "match": "yes" if (n == n_ref and sd == s_ref and abs(round(100 * sd / n, 2) - pct_ref) < 0.011) else "no"})
    write_tsv(f"{TAB}/orientation_check_kind.tsv", list(Krows[0].keys()), Krows)
    print("kind.tsv check rows", len(Krows), "mismatches", sum(1 for r in Krows if r["match"] != "yes"))

    # --- stage totals
    T = collections.defaultdict(collections.Counter)
    for m in MAPS:
        d = data[m]; st = d["stage"]
        for k, v in d["summary"].items():
            if k.endswith("\tall"):
                T[st].update(v)
    rows = []
    for st in STAGES:
        c = T[st]; n = c["contacts"]
        rows.append({"stage": st, "contacts": n, "both_on_satellite": c["both_on_the_satellite"],
                     "pc_both_sat": round(100 * c["both_on_the_satellite"] / n, 2),
                     "same_strand_of_satellite": c["same_strand_of_the_satellite"],
                     "pc_same_strand_of_both_sat": round(100 * c["same_strand_of_the_satellite"] / c["both_on_the_satellite"], 4),
                     "pc_opposite_strand_of_both_sat": round(100 * (1 - c["same_strand_of_the_satellite"] / c["both_on_the_satellite"]), 4),
                     "same_direction_telomere": c["same_direction_telomere"],
                     "pc_same_direction_telomere": round(100 * c["same_direction_telomere"] / n, 2),
                     "same_direction_both_sat": c["same_direction_both_sat"],
                     "same_direction_not_both_sat": c["same_direction_not_both_sat"],
                     "within_1_kb": c["within_1_kb_of_cut_sites"],
                     "within_1_kb_not_both_sat": c["within_1_kb,_not_both_on_the_satellite"],
                     "same_dir_within_1_kb_not_both_sat": c["same_direction,_within_1_kb,_not_both_on_the_satellite"],
                     "pc_same_dir_among_near_not_both": round(100 * c["same_direction,_within_1_kb,_not_both_on_the_satellite"] / c["within_1_kb,_not_both_on_the_satellite"], 2),
                     "within_500": c["within_500"], "within_2_kb": c["within_2_kb"]})
    write_tsv(f"{TAB}/stage_totals.tsv", list(rows[0].keys()), rows)
    tot = sum(T[s]["contacts"] for s in STAGES)
    print("total contacts", tot, "both sat", sum(T[s]["both_on_the_satellite"] for s in STAGES),
          "same strand", sum(T[s]["same_strand_of_the_satellite"] for s in STAGES))


    # --- aggregate confidence levels over all maps (all stages): calibration of direction diagnostics
    TOT = collections.defaultdict(collections.Counter)
    for m in MAPS:
        d = data[m]
        for k, v in d["summary"].items():
            L = k.split("\t")[1]
            TOT[L].update(v)
    rows = []
    for L, c in TOT.items():
        n = c["contacts"]; bs = c["both_on_the_satellite"]; nbs = n - bs
        near = c["within_1_kb,_not_both_on_the_satellite"]
        rows.append({"contacts_kind": L, "contacts": n, "both_on_satellite": bs,
                     "not_both_on_satellite": nbs,
                     "pc_both_sat": round(100 * bs / n, 3),
                     "pc_opposite_sat_unit_of_both_sat": round(100 * (1 - c["same_strand_of_the_satellite"] / bs), 4) if bs else "",
                     "same_direction_telomere": c["same_direction_telomere"],
                     "pc_same_direction_all": round(100 * c["same_direction_telomere"] / n, 2),
                     "same_direction_not_both_sat": c["same_direction_not_both_sat"],
                     "pc_same_direction_not_both_sat": round(100 * c["same_direction_not_both_sat"] / nbs, 2) if nbs else "",
                     "within_1_kb_not_both_sat": near,
                     "same_dir_within_1_kb_not_both_sat": c["same_direction,_within_1_kb,_not_both_on_the_satellite"],
                     "pc_same_dir_among_near1k_not_both": round(100 * c["same_direction,_within_1_kb,_not_both_on_the_satellite"] / near, 2) if near else ""})
    write_tsv(f"{TAB}/orientation_confidence_summary.tsv", list(rows[0].keys()), rows)

    # --- cut-site distance threshold table from hist
    # hist keys: all \t level \t kind \t bothsat \t binidx; edges stored in JSON
    edges = data[MAPS[0]]["edges"]
    H = collections.defaultdict(collections.Counter)
    for m in MAPS + ["mousetrue72"]:
        d = data[m]; st = d.get("stage", m)
        for k, v in d["hist"].items():
            parts = k.split("\t"); L, lvl, kd, both, bi = parts[0], parts[1], parts[2], int(parts[3]), int(parts[4])
            H[(st, lvl, kd, both)][bi] += v
    # add an "all" level summing confidence levels for each stage/kind/both
    H2 = collections.defaultdict(collections.Counter)
    for (st, lvl, kd, both), cc in H.items():
        H2[(st, lvl, kd, both)].update(cc)
        H2[(st, "all", kd, both)].update(cc)
    H = H2
    rows = []
    for (st, lvl, kd, both), cc in sorted(H.items()):
        ntot = sum(cc.values())
        for thr_i, thr in [(4, 100), (5, 200), (6, 500), (7, 1000), (8, 2000), (9, 5000), (10, 10000)]:
            # bins are [edges[i], edges[i+1]) except last
            cum = sum(v for i, v in cc.items() if i < thr_i)
            rows.append({"stage": st, "contacts_kind": lvl, "pair_kind": kd, "both_on_satellite": both,
                         "cutdist_threshold_bp": thr, "contacts_lt_threshold": cum, "contacts": ntot,
                         "fraction": round(cum / ntot, 6) if ntot else ""})
    write_tsv(f"{TAB}/cutdist_thresholds.tsv", ["stage", "contacts_kind", "pair_kind", "both_on_satellite",
                                                "cutdist_threshold_bp", "contacts_lt_threshold", "contacts", "fraction"], rows)

    # --- MAPQ table
    Mq = collections.defaultdict(collections.Counter)
    for m in MAPS:
        d = data[m]; st = d["stage"]
        for k, v in d["mapq"].items():
            _, kd, mq = k.split("\t")
            Mq[(st, kd, int(mq))].update(v)
    rows = []
    for (st, kd, mq), c in sorted(Mq.items()):
        n = c.get("contacts", 0)
        if not n: continue
        rows.append({"stage": st, "pair_kind": kd, "mapq_min": mq, "contacts": n,
                     "both_on_satellite": c.get("both_sat", 0),
                     "pc_both_sat": round(100 * c.get("both_sat", 0) / n, 2),
                     "same_direction_telomere": c.get("same_dir", 0),
                     "pc_same_direction": round(100 * c.get("same_dir", 0) / n, 2)})
    write_tsv(f"{TAB}/mapq_orientation.tsv", ["stage", "pair_kind", "mapq_min", "contacts", "both_on_satellite",
                                             "pc_both_sat", "same_direction_telomere", "pc_same_direction"], rows)

if __name__ == "__main__":
    main()
