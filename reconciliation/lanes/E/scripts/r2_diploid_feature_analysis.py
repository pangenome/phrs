#!/usr/bin/env python3
"""Round-2 diploid molecule feature analysis.

Uses the GATC index (work/r2_gatc_index.npz) to compute, for every diploid
PHR-PHR read pair in the target cells and for matched ordinary trans / short-cis
controls, the distance from each mate's 5' end in reading direction to the next
GATC (sum over the two mates), plus orientation metrics:
  - same_direction_telomere: (strand=='+') == arm.endswith('p'), equal for both mates
  - same_strand: strand1 == strand2
Cut-distance thresholds reported: 0.5, 1, 2 kb.  Control direction percentages
use the full 600k-line sample per run (r2_controls_summary_<run>.tsv); control
cut distances use the stratified reservoir sample (r2_controls_sample_<run>).

Writes:
  tables/r2_target_retained_reads.tsv
  tables/r2_target_cell_support_by_run.tsv
  tables/r2_diploid_feature_summary.tsv
  tables/r2_cutdist_thresholds.tsv
"""
import collections, csv, gzip, os, re, statistics
import numpy as np

ROOT = "/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T"
WORK = "work"
TAB = "tables"
STAGES = ["leptotene", "zygotene", "pachytene", "diplotene"]
RUNS = [f"{s}_rep{r}" for s in STAGES for r in (1, 2)]
CUTS = (500, 1000, 2000)


def load_gatc():
    z = np.load(f"{WORK}/r2_gatc_index.npz")
    return {k: z[k] for k in z.files}


def load_flank_bounds():
    out = {}
    for l in open(f"{ROOT}/subtelo_1Mb/mouse_subtelo_1Mb_trimmed.fa.gz.fai"):
        name = l.split("\t")[0]
        m = re.match(r"^(B6#1|CAST#2)#(chr[0-9XY]+)_(p|q)arm:(\d+)-(\d+)$", name)
        if not m:
            continue
        sample, chrom, arm, fstart, fend = m.groups()
        chrname = chrom + ("_PATERNAL" if sample.startswith("B6") else "_MATERNAL")
        out[(chrname, f"{chrom}_{arm}")] = (int(fstart) - 1, int(fend))
    return out


def gcdist(arr, pos, strand):
    c = pos - 1
    if strand == "+":
        i = int(np.searchsorted(arr, c, side="left"))
        return 10 ** 6 if i >= len(arr) else int(arr[i] - c)
    e = c + 1
    i = int(np.searchsorted(arr, e, side="left")) - 1
    return 10 ** 6 if i < 0 else int(e - arr[i])


def gcdist_dom(arr, pos, strand, lo, hi):
    c = pos - 1
    if strand == "+":
        i = int(np.searchsorted(arr, c, side="left"))
        if i >= len(arr) or arr[i] >= hi:
            return 10 ** 6
        return int(arr[i] - c)
    e = c + 1
    i = int(np.searchsorted(arr, e, side="left")) - 1
    if i < 0 or arr[i] < lo:
        return 10 ** 6
    return int(e - arr[i])


def cut_flags(s):
    return tuple(int(s <= c) for c in CUTS)


def new_counter():
    return collections.Counter()


def add_cut(c, s, prefix=""):
    for cut, ok in zip(CUTS, cut_flags(s)):
        if ok:
            c[f"{prefix}le{cut}"] += 1


def main():
    gatc = load_gatc()
    bounds = load_flank_bounds()
    # ---------------- target reads ----------------
    cell_rows = []  # per run x cell x subset
    retained_detail = []
    target_groups = collections.defaultdict(collections.Counter)
    # aggregate per (run, arm_pair, subset) across all target reads
    cell_acc = collections.defaultdict(collections.Counter)
    for run in RUNS:
        stage, rep = run.split("_rep")
        f = f"{WORK}/r2_phr_target_reads_{run}.tsv.gz"
        with gzip.open(f, "rt") as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            for x in rd:
                c1, c2 = x["chrom1"], x["chrom2"]
                p1, p2 = int(x["pos1"]), int(x["pos2"])
                s1, s2 = x["strand1"], x["strand2"]
                a1, a2 = x["arm1"], x["arm2"]
                ap = x["arm_pair"]; reason = x["selection_reason"]
                retained = int(x["sat050_retained"])
                d1 = gcdist(gatc[c1], p1, s1); d2 = gcdist(gatc[c2], p2, s2)
                ds = d1 + d2
                lo1, hi1 = bounds.get((c1, a1), (0, 10 ** 9))
                lo2, hi2 = bounds.get((c2, a2), (0, 10 ** 9))
                dd1 = gcdist_dom(gatc[c1], p1, s1, lo1, hi1)
                dd2 = gcdist_dom(gatc[c2], p2, s2, lo2, hi2)
                dds = dd1 + dd2
                mqmin = int(x["mapq_min"])
                same_dir = int(x["same_dir_telomere"]); same_strand = int(x["same_strand"])
                subsets = [("all", True), ("sat050_retained", retained == 1), ("sat050_masked", retained == 0)]
                for sub, ok in subsets:
                    if not ok:
                        continue
                    key = (run, ap, sub)
                    c = cell_acc[key]
                    c["reads"] += 1; c["same_dir"] += same_dir; c["same_strand"] += same_strand
                    add_cut(c, ds); add_cut(c, dds, "dom_")
                    if same_dir:
                        c["same_dir_near"] += int(ds <= 1000)
                        c["same_dir_near500"] += int(ds <= 500)
                        c["same_dir_near2000"] += int(ds <= 2000)
                        c["same_dir_dom_near"] += int(dds <= 1000)
                    c["mq_le1"] += mqmin <= 1; c["mq_ge10"] += mqmin >= 10; c["mq_ge20"] += mqmin >= 20
                # group-level summaries
                gkeys = ["target_all"]
                if retained:
                    gkeys += ["target_retained_all", f"target_retained_{reason}"]
                else:
                    gkeys += ["target_masked_all"]
                for gk in gkeys:
                    c = target_groups[(run, gk)]
                    c["reads"] += 1; c["same_dir"] += same_dir; c["same_strand"] += same_strand
                    add_cut(c, ds); add_cut(c, dds, "dom_")
                    c["same_dir_near"] += int(same_dir and ds <= 1000)
                    c["same_dir_near500"] += int(same_dir and ds <= 500)
                    c["same_dir_near2000"] += int(same_dir and ds <= 2000)
                    c["same_dir_dom_near"] += int(same_dir and dds <= 1000)
                    c["mq_le1"] += mqmin <= 1; c["mq_ge10"] += mqmin >= 10; c["mq_ge20"] += mqmin >= 20
                    c["cutsum_sum"] += min(ds, 2000)
                    c["n_cut"] += 1
                if retained:
                    retained_detail.append((run, stage, rep, x["read"], c1, p1, s1, a1, c2, p2, s2, a2,
                                            x["pair_kind"], ap, reason, same_dir, same_strand,
                                            mqmin, d1, d2, ds, dd1, dd2, dds,
                                            *cut_flags(ds), int(same_dir and ds <= 1000),
                                            *cut_flags(dds), int(same_dir and dds <= 1000)))
    # ---------------- extra PHR sample ----------------
    extra_groups = collections.defaultdict(collections.Counter)
    for run in RUNS:
        f = f"{WORK}/r2_phr_extra_sample_{run}.tsv.gz"
        with gzip.open(f, "rt") as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            for x in rd:
                c1, c2 = x["chrom1"], x["chrom2"]
                p1, p2 = int(x["pos1"]), int(x["pos2"])
                d1 = gcdist(gatc[c1], p1, x["strand1"]); d2 = gcdist(gatc[c2], p2, x["strand2"])
                ds = d1 + d2; mqmin = int(x["mapq_min"])
                same_dir = int(x["same_dir_telomere"]); retained = int(x["sat050_retained"])
                for gk in (["other_phr_all", "other_phr_retained"] if retained else ["other_phr_all"]):
                    c = extra_groups[(run, gk)]
                    c["reads"] += 1; c["same_dir"] += same_dir; c["same_strand"] += int(x["same_strand"])
                    add_cut(c, ds)
                    c["same_dir_near"] += int(same_dir and ds <= 1000)
                    c["same_dir_near500"] += int(same_dir and ds <= 500)
                    c["same_dir_near2000"] += int(same_dir and ds <= 2000)
                    c["mq_le1"] += mqmin <= 1; c["mq_ge10"] += mqmin >= 10; c["mq_ge20"] += mqmin >= 20
    # ---------------- controls: full summary for direction, sample for cut distances ----------------
    control_dir = collections.defaultdict(collections.Counter)
    control_cut = collections.defaultdict(collections.Counter)
    control_sample_by_stratum = collections.defaultdict(collections.Counter)
    for run in RUNS:
        # full-sample direction counts
        with open(f"{WORK}/r2_controls_summary_{run}.tsv") as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            by = {}
            for x in rd:
                g = x["group"]; st = x["mq_stratum"]
                c = collections.Counter()
                for k in ("reads", "same_strand", "orient_inward", "orient_outward",
                          "orient_ff", "orient_rr", "orient_plusplus", "orient_plusminus",
                          "orient_minusplus", "orient_minusminus"):
                    c[k] = int(x.get(k) or 0)
                by[(g, st)] = c
            # individual strata
            for (g, st), c in by.items():
                control_dir[(run, f"{g}_{st}")].update(c)
            # high-confidence combinations
            for g in ("trans", "short_cis_20k", "cis_20_50k"):
                for label, strata in (("hiconf10", ("10_19", "ge20")), ("hiconf20", ("ge20",))):
                    c = collections.Counter()
                    for st in strata:
                        c.update(by.get((g, st), {}))
                    control_dir[(run, f"{g}_{label}")].update(c)
        # detailed sample cut distances
        with gzip.open(f"{WORK}/r2_controls_sample_{run}.tsv.gz", "rt") as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            for x in rd:
                c1, c2 = x["chrom1"], x["chrom2"]
                d1 = gcdist(gatc[c1], int(x["pos1"]), x["strand1"])
                d2 = gcdist(gatc[c2], int(x["pos2"]), x["strand2"])
                ds = d1 + d2
                g = x["group"]; st = x["mq_stratum"]; mqmin = int(x["mapq_min"])
                same_strand = int(x["same_strand"])
                for gk in (f"{g}_{st}", f"{g}_all"):
                    c = control_cut[(run, gk)]
                    c["reads"] += 1; c["same_strand"] += same_strand
                    add_cut(c, ds); c["cutsum_sum"] += min(ds, 2000); c["n_cut"] += 1
                c = control_sample_by_stratum[(run, g, st)]; c["reads"] += 1
    # ---------------- write retained detail ----------------
    dcols = ["run", "stage", "rep", "read", "chrom1", "pos1", "strand1", "arm1",
             "chrom2", "pos2", "strand2", "arm2", "pair_kind", "arm_pair", "selection_reason",
             "same_dir_telomere", "same_strand", "mapq_min", "cut1", "cut2", "cutsum",
             "cut1_domain", "cut2_domain", "cutsum_domain",
             "le500", "le1000", "le2000", "same_dir_le1000",
             "dom_le500", "dom_le1000", "dom_le2000", "same_dir_dom_le1000"]
    with open(f"{TAB}/r2_target_retained_reads.tsv", "w") as o:
        o.write("\t".join(dcols) + "\n")
        for r in retained_detail:
            o.write("\t".join(str(v) for v in r) + "\n")
    # ---------------- cell support by run ----------------
    ccols = ["run", "stage", "rep", "arm_pair", "subset", "reads", "same_dir", "same_strand",
             "le500", "le1000", "le2000", "same_dir_le500", "same_dir_le1000", "same_dir_le2000",
             "dom_le500", "dom_le1000", "dom_le2000", "same_dir_dom_le1000",
             "mq_le1", "mq_ge10", "mq_ge20"]
    with open(f"{TAB}/r2_target_cell_support_by_run.tsv", "w") as o:
        o.write("\t".join(ccols) + "\n")
        for (run, ap, sub), c in sorted(cell_acc.items()):
            stage, rep = run.split("_rep")
            o.write("\t".join(str(v) for v in [
                run, stage, rep, ap, sub, c["reads"], c["same_dir"], c["same_strand"],
                c["le500"], c["le1000"], c["le2000"],
                c["same_dir_near500"], c["same_dir_near"], c["same_dir_near2000"],
                c["dom_le500"], c["dom_le1000"], c["dom_le2000"], c["same_dir_dom_near"],
                c["mq_le1"], c["mq_ge10"], c["mq_ge20"]]) + "\n")

    # ---------------- feature summary table ----------------
    def summarize_counter(c):
        n = c.get("reads", 0)
        out = dict(n=n)
        if n == 0:
            return out
        out.update(
            same_dir_pct=round(100 * c.get("same_dir", 0) / n, 2),
            same_strand_pct=round(100 * c.get("same_strand", 0) / n, 2),
            pct_le500=round(100 * c.get("le500", 0) / n, 2),
            pct_le1000=round(100 * c.get("le1000", 0) / n, 2),
            pct_le2000=round(100 * c.get("le2000", 0) / n, 2),
            same_dir_le1000_pct=round(100 * c.get("same_dir_near", 0) / n, 2),
            dom_le1000_pct=round(100 * c.get("dom_le1000", 0) / n, 2) if "dom_le1000" in c else "",
            pct_mq_le1=round(100 * c.get("mq_le1", 0) / n, 2),
            pct_mq_ge10=round(100 * c.get("mq_ge10", 0) / n, 2),
            pct_mq_ge20=round(100 * c.get("mq_ge20", 0) / n, 2),
        )
        return out

    frows = []
    # target groups by run and pooled
    tg_all = collections.defaultdict(collections.Counter)
    for (run, gk), c in target_groups.items():
        s = summarize_counter(c); s.update(run=run, source="target", group=gk)
        frows.append(s)
        tg_all[gk].update(c)
    for gk, c in tg_all.items():
        s = summarize_counter(c); s.update(run="all", source="target", group=gk)
        frows.append(s)
    # extra groups
    eg_all = collections.defaultdict(collections.Counter)
    for (run, gk), c in extra_groups.items():
        s = summarize_counter(c); s.update(run=run, source="phr_sample", group=gk)
        frows.append(s); eg_all[gk].update(c)
    for gk, c in eg_all.items():
        s = summarize_counter(c); s.update(run="all", source="phr_sample", group=gk)
        frows.append(s)
    # controls direction by run/pooled (full sample)
    cd_all = collections.defaultdict(collections.Counter)
    for (run, gk), c in control_dir.items():
        n = c["reads"]
        s = dict(run=run, source="control_dir", group=gk, n=n)
        if n:
            s["same_strand_pct"] = round(100 * c["same_strand"] / n, 2)
            for k, col in (("inward", "orient_inward_pct"), ("outward", "orient_outward_pct"),
                           ("ff", "orient_ff_pct"), ("rr", "orient_rr_pct"),
                           ("plusplus", "orient_plusplus_pct"), ("plusminus", "orient_plusminus_pct"),
                           ("minusplus", "orient_minusplus_pct"), ("minusminus", "orient_minusminus_pct")):
                s[col] = round(100 * c.get("orient_" + k, 0) / n, 2)
        frows.append(s)
        cd_all[gk].update(c)
    for gk, c in cd_all.items():
        n = c["reads"]
        s = dict(run="all", source="control_dir", group=gk, n=n)
        if n:
            s["same_strand_pct"] = round(100 * c["same_strand"] / n, 2)
            for k, col in (("inward", "orient_inward_pct"), ("outward", "orient_outward_pct"),
                           ("ff", "orient_ff_pct"), ("rr", "orient_rr_pct"),
                           ("plusplus", "orient_plusplus_pct"), ("plusminus", "orient_plusminus_pct"),
                           ("minusplus", "orient_minusplus_pct"), ("minusminus", "orient_minusminus_pct")):
                s[col] = round(100 * c.get("orient_" + k, 0) / n, 2)
        frows.append(s)
    # controls cut-distance by stratum and all (detailed sample)
    cc_all = collections.defaultdict(collections.Counter)
    for (run, gk), c in control_cut.items():
        s = summarize_counter(c); s.update(run=run, source="control_cut", group=gk)
        s["same_dir_pct"] = ""
        s["same_strand_pct"] = round(100 * c["same_strand"] / c["reads"], 2) if c["reads"] else ""
        frows.append(s); cc_all[gk].update(c)
    for gk, c in cc_all.items():
        s = summarize_counter(c); s.update(run="all", source="control_cut", group=gk)
        s["same_dir_pct"] = ""
        s["same_strand_pct"] = round(100 * c["same_strand"] / c["reads"], 2) if c["reads"] else ""
        frows.append(s)
    fcols = ["run", "source", "group", "n", "same_dir_pct", "same_strand_pct",
             "pct_le500", "pct_le1000", "pct_le2000", "same_dir_le1000_pct", "dom_le1000_pct",
             "pct_mq_le1", "pct_mq_ge10", "pct_mq_ge20",
             "orient_inward_pct", "orient_outward_pct", "orient_ff_pct", "orient_rr_pct",
             "orient_plusplus_pct", "orient_plusminus_pct", "orient_minusplus_pct", "orient_minusminus_pct"]
    with open(f"{TAB}/r2_diploid_feature_summary.tsv", "w") as o:
        o.write("\t".join(fcols) + "\n")
        for s in frows:
            o.write("\t".join(str(s.get(c, "")) for c in fcols) + "\n")
    # ---------------- cutdist threshold long table (target + controls) ----------------
    trows = []
    def add_thr_rows(source, group, run, c):
        n = c.get("reads", 0)
        if n == 0:
            return
        for cut in CUTS:
            key = {500: "same_dir_near500", 1000: "same_dir_near", 2000: "same_dir_near2000"}[cut]
            trows.append(dict(source=source, group=group, run=run, threshold_bp=cut,
                              n=n, le=int(c.get(f"le{cut}", 0)),
                              pct=round(100 * c.get(f"le{cut}", 0) / n, 2),
                              same_dir_le=int(c.get(key, 0)),
                              same_dir_le_pct=round(100 * c.get(key, 0) / n, 2)))
    for gk in ("target_retained_all", "target_retained_pp_top", "target_retained_pq_top",
               "target_retained_qq_positive", "target_all", "target_masked_all"):
        if gk in tg_all:
            add_thr_rows("target", gk, "all", tg_all[gk])
        for (run, g), c in target_groups.items():
            if g == gk:
                add_thr_rows("target", gk, run, c)
    if "other_phr_all" in eg_all:
        add_thr_rows("phr_sample", "other_phr_all", "all", eg_all["other_phr_all"])
    for (run, gk), c in control_cut.items():
        add_thr_rows("control_cut", gk, run, c)
    for gk, c in cc_all.items():
        add_thr_rows("control_cut", gk, "all", c)
    tcols = ["source", "group", "run", "threshold_bp", "n", "le", "pct", "same_dir_le", "same_dir_le_pct"]
    with open(f"{TAB}/r2_cutdist_thresholds.tsv", "w") as o:
        o.write("\t".join(tcols) + "\n")
        for r in trows:
            o.write("\t".join(str(r[c]) for c in tcols) + "\n")
    print("retained detail", len(retained_detail), "cell rows", len(cell_acc), "feature rows", len(frows), "cut rows", len(trows))


if __name__ == "__main__":
    main()
