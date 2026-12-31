#!/usr/bin/env python3
"""Join diploid target supporting molecules to the independent haploid B6+XY
remap tables (simhic_final33/realdist/contact_reads/<run>.wg.tsv and .tsv.gz).

The haploid remap gives, for each read pair that falls in two haploid PHRs:
  - extra_edits / own edits (the Lane E placement-alternative and certainty rule)
  - alternative arm assignments (end_a, end_b)
  - per-mate read sequences, from which the satellite-unit strand is computed
    with the exact Lane E definition (120-bp unit 11-mers, >=15% and >5x the
    other strand).
Reads absent from the haploid PHR contact table are retained as "not found".

Writes:
  tables/r2_target_retained_haploid_join.tsv
  tables/r2_target_haploid_join_summary.tsv
"""
import collections, csv, gzip, os, re

X = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
CR = f"{X}/realdist/contact_reads"
WORK = "work"
TAB = "tables"
STAGES = ["leptotene", "zygotene", "pachytene", "diplotene"]
RUNS = [f"{s}_rep{r}" for s in STAGES for r in (1, 2)]

UNIT = ("GGAAAATGATAAAAACCACACTGTAGAACATATTAGATGAGTGAGTTACACTGAAAAACACATTCGTTGGAAACGGGATTTGT"
        "AGAACAGTGTATATCAATGAGTTACAATGAGAAACAT")


def rc(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


FU = UNIT * 2; BU = rc(UNIT) * 2
F = {FU[i:i + 11] for i in range(len(FU))}
B = {BU[i:i + 11] for i in range(len(BU))}
LOOK = {k: 1 for k in F}
LOOK.update({k: 2 for k in B})


def sat_strand(seq, strand):
    s = seq.upper(); n = len(s) - 10; f = b = 0
    if n <= 0:
        return "."
    get = LOOK.get
    for i in range(n):
        v = get(s[i:i + 11], 0)
        if v == 1: f += 1
        elif v == 2: b += 1
    v = "+" if f >= .15 * n and f > 5 * b else "-" if b >= .15 * n and b > 5 * f else "."
    if strand == "+" or v == ".":
        return v
    return "-+"["-+".index(v) - 1]


def main():
    detail = []
    summary = collections.defaultdict(collections.Counter)
    for run in RUNS:
        stage, rep = run.split("_rep")
        tf = f"{WORK}/r2_phr_target_reads_{run}.tsv.gz"
        trows = []
        all_ids = set(); ret_ids = set()
        with gzip.open(tf, "rt") as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            for x in rd:
                trows.append(x); all_ids.add(x["read"])
                if x["sat050_retained"] == "1":
                    ret_ids.add(x["read"])
        # haploid wg table
        wg = {}
        with open(f"{CR}/{run}.wg.tsv") as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            for x in rd:
                if x["read"] in all_ids:
                    wg[x["read"]] = x
        # haploid read sequences / monomer ends for retained reads
        mon = collections.defaultdict(list)
        if ret_ids:
            with gzip.open(f"{CR}/{run}.tsv.gz", "rt") as fh:
                rd = csv.DictReader(fh, delimiter="\t")
                for x in rd:
                    if x["read"] in ret_ids:
                        mon[x["read"]].append(x)
        for x in trows:
            retained = x["sat050_retained"] == "1"
            w = wg.get(x["read"])
            hap_found = int(w is not None)
            hap_end_pair = ""; hap_same_arm = ""; extra = own = ""
            certain = strict = ""
            hap_mapq_min = ""
            if w:
                ea, eb = w["end_a"], w["end_b"]
                hap_end_pair = "--".join(sorted((ea, eb)))
                hap_same_arm = int(hap_end_pair == x["arm_pair"])
                ef = int(w["extra_edits"]); own_v = max(int(w["edits_a"]), int(w["edits_b"]))
                extra = ef; own = own_v
                certain = int(own_v <= 10 and ef >= 3)
                strict = int(own_v <= 10 and ef >= 9)
                hap_mapq_min = min(int(w["mapq_a"]), int(w["mapq_b"]))
            sat_a = sat_b = ""; both_sat = ""; same_unit = ""; hap_same_dir = ""
            if retained and w:
                ms = mon.get(x["read"], [])
                if len(ms) >= 2:
                    m1, m2 = ms[0], ms[1]
                    sat_a = sat_strand(m1["sequence"], m1["strand"])
                    sat_b = sat_strand(m2["sequence"], m2["strand"])
                    both_sat = int("." not in (sat_a, sat_b))
                    same_unit = int(both_sat and sat_a == sat_b)
                    aw1 = (m1["strand"] == "+") == m1["end"].endswith("p")
                    aw2 = (m2["strand"] == "+") == m2["end"].endswith("p")
                    hap_same_dir = int(aw1 == aw2)
            if retained:
                detail.append((run, stage, rep, x["read"], x["arm_pair"], x["selection_reason"],
                               x["pair_kind"], x["same_dir_telomere"], x["mapq_min"],
                               hap_found, hap_end_pair, hap_same_arm, hap_mapq_min,
                               w["edits_a"] if w else "", w["edits_b"] if w else "",
                               extra, own, certain, strict,
                               sat_a, sat_b, both_sat, same_unit, hap_same_dir))
                for gk in ("target_retained_all", f"target_retained_{x['selection_reason']}"):
                    c = summary[(run, gk)]
                    c["n"] += 1; c["found"] += hap_found
                    if w:
                        c["same_arm"] += int(hap_same_arm)
                        c["certain"] += int(certain); c["strict"] += int(strict)
                        c["both_sat"] += int(both_sat) if both_sat != "" else 0
                        c["same_unit"] += int(same_unit) if same_unit != "" else 0
                        c["same_dir"] += int(hap_same_dir) if hap_same_dir != "" else 0
                        c["seq_checked"] += int(both_sat != "")
                    c["extra_sum"] += int(extra) if w else 0
                    c["extra_n"] += 1 if w else 0
            # all target rows summary (wg only)
            for gk in ("target_all",):
                c = summary[(run, gk)]
                c["n"] += 1; c["found"] += hap_found
                if w:
                    c["same_arm"] += int(hap_same_arm)
                    c["certain"] += int(certain); c["strict"] += int(strict)
                    c["extra_sum"] += int(extra); c["extra_n"] += 1
    dcols = ["run", "stage", "rep", "read", "arm_pair", "selection_reason", "pair_kind",
             "diploid_same_dir_telomere", "diploid_mapq_min", "hap_found", "hap_end_pair",
             "hap_same_arm_pair", "hap_mapq_min", "hap_edits_a", "hap_edits_b", "hap_extra_edits",
             "hap_own_edits", "hap_certain", "hap_strict", "hap_sat_strand_a", "hap_sat_strand_b",
             "hap_both_sat", "hap_same_sat_unit", "hap_same_dir_telomere"]
    with open(f"{TAB}/r2_target_retained_haploid_join.tsv", "w") as o:
        o.write("\t".join(dcols) + "\n")
        for r in detail:
            o.write("\t".join(str(v) for v in r) + "\n")
    # pooled summaries
    pooled = collections.defaultdict(collections.Counter)
    for (run, gk), c in summary.items():
        pooled[gk].update(c)
    cols = ["run", "group", "n", "found", "found_pct", "same_arm_pct_of_found",
            "certain_pct_of_found", "strict_pct_of_found", "mean_extra_edits_of_found",
            "seq_checked", "both_sat_pct", "same_unit_pct_of_both_sat", "hap_same_dir_pct_of_found"]
    with open(f"{TAB}/r2_target_haploid_join_summary.tsv", "w") as o:
        o.write("\t".join(cols) + "\n")
        for gk in ("target_retained_all", "target_retained_pp_top", "target_retained_pq_top",
                   "target_retained_qq_positive", "target_all"):
            c = pooled.get(gk, {})
            if not c:
                continue
            n = c["n"]; fnd = c["found"]
            row = [ "all", gk, n, fnd,
                    round(100 * fnd / n, 2) if n else "",
                    round(100 * c["same_arm"] / fnd, 2) if fnd else "",
                    round(100 * c["certain"] / fnd, 2) if fnd else "",
                    round(100 * c["strict"] / fnd, 2) if fnd else "",
                    round(c["extra_sum"] / c["extra_n"], 3) if c["extra_n"] else "",
                    c.get("seq_checked", 0),
                    round(100 * c.get("both_sat", 0) / c["seq_checked"], 2) if c.get("seq_checked") else "",
                    round(100 * c.get("same_unit", 0) / c["both_sat"], 2) if c.get("both_sat") else "",
                    round(100 * c.get("same_dir", 0) / fnd, 2) if fnd and c.get("seq_checked") else ""]
            o.write("\t".join(str(v) for v in row) + "\n")
        for (run, gk), c in sorted(summary.items()):
            n = c["n"]; fnd = c["found"]
            row = [ run, gk, n, fnd,
                    round(100 * fnd / n, 2) if n else "",
                    round(100 * c["same_arm"] / fnd, 2) if fnd else "",
                    round(100 * c["certain"] / fnd, 2) if fnd else "",
                    round(100 * c["strict"] / fnd, 2) if fnd else "",
                    round(c["extra_sum"] / c["extra_n"], 3) if c["extra_n"] else "",
                    c.get("seq_checked", 0),
                    round(100 * c.get("both_sat", 0) / c["seq_checked"], 2) if c.get("seq_checked") else "",
                    round(100 * c.get("same_unit", 0) / c["both_sat"], 2) if c.get("both_sat") else "",
                    round(100 * c.get("same_dir", 0) / fnd, 2) if fnd and c.get("seq_checked") else ""]
            o.write("\t".join(str(v) for v in row) + "\n")
    print("detail", len(detail), "summary groups", len(summary))


if __name__ == "__main__":
    main()
