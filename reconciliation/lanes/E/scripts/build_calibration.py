#!/usr/bin/env python3
"""Calibration of genuine-ligation vs uncut-fragment expectations and cut-site distance facts.

Writes tables/orientation_calibration.tsv and tables/cutdist_facts.tsv.
"""
import csv, gzip, re
import numpy as np

X = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"

def rows(path):
    return list(csv.DictReader(open(path), delimiter="\t"))

def main():
    conf = {r["contacts_kind"]: r for r in rows("tables/orientation_confidence_summary.tsv")}
    true = {r["contacts_kind"]: r for r in rows("tables/orientation_by_map.tsv") if r["map"] == "mousetrue72"}
    cal = []
    def add(subset, source, stat, value, note=""):
        cal.append(dict(subset=subset, source=source, statistic=stat, value=value, note=note))
    # real contacts
    for L in ("all", "one chromosome explains it", "certain", "certain, 9 extra edits"):
        r = conf[L]
        add(L, "real 8 maps", "contacts", r["contacts"])
        add(L, "real 8 maps", "both_on_satellite_pct", r["pc_both_sat"])
        add(L, "real 8 maps", "opposite_satellite_unit_pct_of_both_sat", r["pc_opposite_sat_unit_of_both_sat"])
        add(L, "real 8 maps", "same_direction_telomere_pct_of_not_both_sat", r["pc_same_direction_not_both_sat"])
        add(L, "real 8 maps", "within_1kb_not_both_sat", r["within_1_kb_not_both_sat"])
        add(L, "real 8 maps", "same_direction_pct_among_within_1kb_not_both_sat", r["pc_same_dir_among_near1k_not_both"])
    # simulated true contacts
    for L in ("all", "certain", "certain, 9 extra edits"):
        r = true[L]
        add(L, "mousetrue72 simulated true contacts", "contacts", r["contacts"])
        add(L, "mousetrue72 simulated true contacts", "both_on_satellite_pct", r["pc_both_sat"])
        add(L, "mousetrue72 simulated true contacts", "same_strand_pct_of_both_sat", r["pc_same_strand_of_both_sat"])
        add(L, "mousetrue72 simulated true contacts", "same_direction_pct_all", r["pc_same_direction"])
        add(L, "mousetrue72 simulated true contacts", "within_1kb_not_both_sat", r["within_1_kb_not_both_sat"])
        add(L, "mousetrue72 simulated true contacts", "same_direction_pct_among_within_1kb_not_both_sat", r["pc_same_dir_among_near_not_both"])
    # copes/overlap calibration
    cop = rows("tables/copies_overlap.tsv")
    tot = {k: sum(int(r[k]) for r in cop) for k in cop[0] if k != "map"}
    for k, v in tot.items():
        add("certain contacts", "copies_overlap (8 maps)", k, v)
    add("mousetrue72", "copies_overlap", "certain_overlap", 9, "from mouse_copies_overlap.run_map('mousetrue72')")
    add("mousetrue72", "copies_overlap", "certain_copies", 0)
    # cut-site facts
    fa = f"{X}/mouse_null.ext.fa.gz"
    sp = []; nsite = 0; totbp = 0
    name = None; buf = []
    def proc(s):
        nonlocal nsite, totbp
        s = s.upper(); totbp += len(s)
        q = [m.start() for m in re.finditer("(?=GATC)", s)]
        nsite += len(q); sp.extend(np.diff(q).tolist())
    with gzip.open(fa, "rt") as f:
        for l in f:
            if l.startswith(">"):
                if name: proc("".join(buf))
                name = l[1:].split()[0]; buf = []
            else: buf.append(l.strip())
    proc("".join(buf))
    sp = np.array(sp)
    unit = ("GGAAAATGATAAAAACCACACTGTAGAACATATTAGATGAGTGAGTTACACTGAAAAACACATTCGTTGGAAACGGGATTTGT"
            "AGAACAGTGTATATCAATGAGTTACAATGAGAAACAT")
    cf = [
        ("unit_length_bp", len(unit)), ("unit_GATC_count", unit.count("GATC")),
        ("ext_sequence_bp", totbp), ("ext_GATC_sites", nsite),
        ("ext_GATC_spacing_mean_bp", round(float(sp.mean()), 1)),
        ("ext_GATC_spacing_median_bp", float(np.median(sp))),
        ("ext_GATC_spacing_p90_bp", float(np.percentile(sp, 90))),
        ("ext_GATC_spacing_p95_bp", float(np.percentile(sp, 95))),
        ("ext_GATC_spacing_fraction_gt_1kb", round(float((sp > 1000).mean()), 4)),
    ]
    for k, v in cf:
        add("cut-site facts", "mouse_null.ext.fa.gz", k, v)
    # threshold table: fraction of real all contacts within thresholds (aggregate from stage totals / map)
    ob = rows("tables/orientation_by_map.tsv")
    T = {k: 0 for k in ("contacts", "within_500", "within_1_kb", "within_2_kb", "within_1_kb_not_both_sat",
                        "same_dir_within_1_kb_not_both_sat")}
    for r in ob:
        if r["map"] == "mousetrue72" or r["contacts_kind"] != "all": continue
        for k in T: T[k] += int(r[k])
    add("real all contacts", "8 maps", "contacts_within_500bp_pct", round(100 * T["within_500"] / T["contacts"], 2))
    add("real all contacts", "8 maps", "contacts_within_1kb_pct", round(100 * T["within_1_kb"] / T["contacts"], 2))
    add("real all contacts", "8 maps", "contacts_within_2kb_pct", round(100 * T["within_2_kb"] / T["contacts"], 2))
    nbs = int(conf["all"]["not_both_on_satellite"])
    add("real all contacts", "8 maps", "not_both_sat_contacts_within_1kb_pct", round(100 * T["within_1_kb_not_both_sat"] / nbs, 2))
    add("real all contacts", "8 maps", "not_both_sat_same_direction_pct_among_within_1kb", round(100 * T["same_dir_within_1_kb_not_both_sat"] / T["within_1_kb_not_both_sat"], 2))
    for label, value, note in [
        ("l_expected_same_direction_pct_for_ligation", 50.0, "random relative orientation of two ligated fragments"),
        ("l_expected_same_direction_pct_for_uncut_piece", 0.0, "two mates of one piece point in opposite directions"),
    ]:
        add("model expectation", "definition", label, value, note)
    with open("tables/orientation_calibration.tsv", "w") as o:
        cols = ["subset", "source", "statistic", "value", "note"]
        o.write("\t".join(cols) + "\n")
        for r in cal: o.write("\t".join(str(r[c]) for c in cols) + "\n")
    print("calibration rows", len(cal))

if __name__ == "__main__":
    main()
