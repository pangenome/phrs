#!/usr/bin/env python3
"""Assemble round-2 summary tables from the feature, exposure and haploid-join outputs.

Writes:
  tables/r2_target_cell_summary.tsv   one row per selected target arm pair
  tables/r2_replicate_effects.tsv     per-run target vs matched-control metrics
  tables/r2_corrections_summary.tsv   round-1 -> round-2 corrected numbers
"""
import collections, csv, os

TAB = "tables"
STAGES = ["leptotene", "zygotene", "pachytene", "diplotene"]
RUNS = [f"{s}_rep{r}" for s in STAGES for r in (1, 2)]


def main():
    # target definitions/published contacts
    tgt = {}
    for r in csv.DictReader(open(f"{TAB}/r2_target_cells.tsv"), delimiter="\t"):
        if r["selected"] == "1":
            k = f"{r['arm_a']}--{r['arm_b']}"
            tgt[k] = r
    # exposures from cell exposure table (constant over stages)
    exp = {}
    for r in csv.DictReader(open(f"{TAB}/r2_diploid_cell_exposure_reads.tsv"), delimiter="\t"):
        k = f"{r['arm_a']}--{r['arm_b']}"
        exp[k] = (int(r["exposure_all_bins"]), int(r["exposure_keep50_bins"]),
                  int(r["n_seqpairs"]), int(r["n_seqpairs_keep50"]))
    # per-run support
    sup = collections.defaultdict(collections.Counter)
    for r in csv.DictReader(open(f"{TAB}/r2_target_cell_support_by_run.tsv"), delimiter="\t"):
        c = sup[(r["arm_pair"], r["subset"])]
        for col in ("reads", "same_dir", "same_strand", "le500", "le1000", "le2000",
                    "same_dir_le500", "same_dir_le1000", "same_dir_le2000",
                    "dom_le1000", "mq_le1", "mq_ge10", "mq_ge20"):
            c[col] += int(r[col])
    # haploid join by arm pair (retained detail)
    hap = collections.defaultdict(collections.Counter)
    hj = f"{TAB}/r2_target_retained_haploid_join.tsv"
    if os.path.exists(hj):
        for r in csv.DictReader(open(hj), delimiter="\t"):
            c = hap[r["arm_pair"]]
            c["n"] += 1
            if r["hap_found"] == "1":
                c["found"] += 1
                c["same_arm"] += int(r["hap_same_arm_pair"] == "1")
                c["certain"] += int(r["hap_certain"] == "1")
                c["strict"] += int(r["hap_strict"] == "1")
                c["extra_sum"] += int(r["hap_extra_edits"])
                c["found_n"] += 1
                if r["hap_same_dir_telomere"] != "":
                    c["same_dir_checked"] += 1
                    c["same_dir"] += int(r["hap_same_dir_telomere"] == "1")
    cols = ["arm_pair", "arm_a", "arm_b", "selection_reason", "pair_kind", "similarity",
            "exposure_all_bins", "exposure_keep50_bins", "n_seqpairs", "n_seqpairs_keep50",
            "published_contact_mean", "published_contact_leptotene", "published_contact_diplotene",
            "published_bins_20k_leptotene", "reads_all_8", "reads_retained_8",
            "same_dir_all_8", "same_dir_retained_8", "retained_same_dir_pct",
            "retained_le500", "retained_le1000", "retained_le2000",
            "retained_same_dir_le500", "retained_same_dir_le1000", "retained_same_dir_le2000",
            "retained_dom_le1000", "retained_mq_le1_pct", "retained_mq_ge10_pct",
            "hap_found_pct", "hap_same_arm_pct_of_found", "hap_certain_pct_of_found",
            "hap_mean_extra_edits", "hap_same_dir_pct_of_found",
            "adequately_exposed"]
    with open(f"{TAB}/r2_target_cell_summary.tsv", "w") as o:
        o.write("\t".join(cols) + "\n")
        for k, t in sorted(tgt.items(), key=lambda kv: (kv[1]["selection_reason"], kv[0])):
            a, b = k.split("--")
            ea, ek, ns, nsk = exp.get(k, (0, 0, 0, 0))
            ra = sup[(k, "all")]; rr = sup[(k, "sat050_retained")]
            h = hap.get(k, {})
            n = rr["reads"]
            hf = h.get("found", 0)
            vals = [
                k, a, b, t["selection_reason"], t["pair_kind"], t["similarity"],
                ea, ek, ns, nsk,
                round((float(t["contact_leptotene"]) + float(t["contact_zygotene"]) +
                       float(t["contact_pachytene"]) + float(t["contact_diplotene"])) / 4, 8),
                t["contact_leptotene"], t["contact_diplotene"], t["bins_leptotene"],
                ra["reads"], rr["reads"], ra["same_dir"], rr["same_dir"],
                round(100 * rr["same_dir"] / n, 2) if n else 0,
                rr["le500"], rr["le1000"], rr["le2000"],
                rr["same_dir_le500"], rr["same_dir_le1000"], rr["same_dir_le2000"],
                rr["dom_le1000"],
                round(100 * rr["mq_le1"] / n, 2) if n else "",
                round(100 * rr["mq_ge10"] / n, 2) if n else "",
                round(100 * hf / h["n"], 2) if h.get("n") else "",
                round(100 * h.get("same_arm", 0) / hf, 2) if hf else "",
                round(100 * h.get("certain", 0) / hf, 2) if hf else "",
                round(h.get("extra_sum", 0) / h.get("found_n", 1), 3) if hf else "",
                round(100 * h.get("same_dir", 0) / h["same_dir_checked"], 2) if h.get("same_dir_checked") else "",
                int(ek >= 5 and n >= 20),
            ]
            o.write("\t".join(str(v) for v in vals) + "\n")

    # replicate effects table
    feat = list(csv.DictReader(open(f"{TAB}/r2_diploid_feature_summary.tsv"), delimiter="\t"))
    def index(source, run):
        d = {}
        for r in feat:
            if r["run"] == run and r["source"] == source:
                d[r["group"]] = r
        return d
    groups = [
        ("target", "target_retained_all"),
        ("target", "target_all"),
        ("control", "trans_hiconf10"),
        ("control", "trans_hiconf20"),
        ("control", "trans_le1"),
        ("control", "short_cis_20k_hiconf10"),
        ("control", "short_cis_20k_hiconf20"),
        ("control", "short_cis_20k_le1"),
        ("control", "cis_20_50k_hiconf10"),
    ]
    rcols = ["run", "stage", "group", "n_dir", "same_dir_pct", "same_strand_pct",
             "n_cut", "pct_le500", "pct_le1000", "pct_le2000", "same_dir_le1000_pct",
             "pct_mq_le1", "pct_mq_ge10"]
    with open(f"{TAB}/r2_replicate_effects.tsv", "w") as o:
        o.write("\t".join(rcols) + "\n")
        for run in RUNS:
            td = index("target", run); cd_dir = index("control_dir", run); cd_cut = index("control_cut", run)
            stage = run.split("_rep")[0]
            for src, g in groups:
                if g.startswith("target"):
                    r = td.get(g)
                    if not r: continue
                    o.write("\t".join(str(v) for v in [
                        run, stage, g, r.get("n", ""), r.get("same_dir_pct", ""), r.get("same_strand_pct", ""),
                        r.get("n", ""), r.get("pct_le500", ""), r.get("pct_le1000", ""),
                        r.get("pct_le2000", ""), r.get("same_dir_le1000_pct", ""),
                        r.get("pct_mq_le1", ""), r.get("pct_mq_ge10", "")]) + "\n")
                else:
                    d = cd_dir.get(g)
                    n_dir = d.get("n", "") if d else ""
                    ss = d.get("same_strand_pct", "") if d else ""
                    # control_cut groups exist per MAPQ stratum and *_all; combine hiconf strata
                    def combined_cut(g):
                        if g.endswith("_hiconf20"):
                            return [cd_cut.get(g[:-len("_hiconf20")] + "_ge20")]
                        if g.endswith("_hiconf10"):
                            base = g[:-len("_hiconf10")]
                            return [cd_cut.get(base + "_10_19"), cd_cut.get(base + "_ge20")]
                        return [cd_cut.get(g)]
                    parts = [x for x in combined_cut(g) if x]
                    n_cut = sum(int(x["n"]) for x in parts) if parts else ""
                    def wavg(key):
                        if not parts: return ""
                        return round(sum(float(x[key]) * int(x["n"]) for x in parts) / sum(int(x["n"]) for x in parts), 2)
                    o.write("\t".join(str(v) for v in [
                        run, stage, g, n_dir, "", ss,
                        n_cut, wavg("pct_le500"), wavg("pct_le1000"), wavg("pct_le2000"),
                        "", "", ""]) + "\n")

    # corrections summary
    def get_mantel(path, filt):
        out = {}
        for r in csv.DictReader(open(path), delimiter="\t"):
            if filt(r):
                out.update(r)
        return out
    hm = list(csv.DictReader(open(f"{TAB}/r2_haploid_intersection_mantel.tsv"), delimiter="\t"))
    rs = list(csv.DictReader(open(f"{TAB}/r2_raw_subset_mantel.tsv"), delimiter="\t"))
    ccols = ["topic", "metric", "round1_value", "round2_value", "detail"]
    crows = []
    def add(topic, metric, r1, r2, detail):
        crows.append(dict(topic=topic, metric=metric, round1_value=r1, round2_value=r2, detail=detail))
    # masked haploid unsaturated intersection
    for r in hm:
        if r["res_kb"] == "20" and r["pair_kind"] == "all" and r["stage"] == "leptotene":
            if r["real_variant"] == "haploid_contact_sat0.5":
                add("haploid masked intersection", f"{r['null_variant']} n_pairs", "206 vs 120/187", r["n_arm_pairs"],
                    f"real rho {r['rho_real']} vs null rho {r['rho_null']}; full real set n={r['n_real_full_set']} rho={r['rho_real_full_set']}")
    for st in STAGES:
        r_real = next((x for x in hm if x["real_variant"] == "haploid_contact_sat0.5" and
                       x["null_variant"] == "contactfree_far_sat0.5" and x["pair_kind"] == "all" and
                       x["res_kb"] == "20" and x["stage"] == st), None)
        if r_real:
            add("haploid masked intersection", f"{st} real vs far sat0.5", "unmatched 206 vs 120",
                f"n={r_real['n_arm_pairs']}, real rho={r_real['rho_real']}, null rho={r_real['rho_null']}",
                f"zerocells_both={r_real['n_zero_in_both']}")
    for r in rs:
        if r["universe"] == "all_319" and r["subset"] == "bin50keep":
            add("raw subset zero-exposure fix", f"{r['stage']} bin50keep",
                "0.275-0.345 (319 incl 114 zero-exposure pairs)",
                f"{r['rho']} (n={r['n_arm_pairs']}, dropped={r['n_dropped_zero_exposure']})",
                f"p={r['p_perm']}")
        if r["universe"] == "all_319" and r["subset"] == "bin50keep_same_direction":
            add("raw subset zero-exposure fix", f"{r['stage']} bin50keep_same_direction",
                "-0.12-0.12", f"{r['rho']}", f"n={r['n_arm_pairs']}, nz={r['n_nonzero_pairs']}, p={r['p_perm']}")
    qq = list(csv.DictReader(open(f"{TAB}/r2_qq_shared_counts.tsv"), delimiter="\t"))
    for st in STAGES:
        tot = sum(int(r[f"raw_{st}"]) for r in qq)
        add("shared q-q raw counts", st, "325-461", tot, f"{len(qq)} shared pairs; two of four positive-similarity published q-q pairs involve chr17_q")
    with open(f"{TAB}/r2_corrections_summary.tsv", "w") as o:
        o.write("\t".join(ccols) + "\n")
        for r in crows:
            o.write("\t".join(str(r[c]) for c in ccols) + "\n")
    print("target summary rows", len(tgt), "correction rows", len(crows))


if __name__ == "__main__":
    main()
