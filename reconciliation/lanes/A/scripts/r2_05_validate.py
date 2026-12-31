#!/usr/bin/env python3
"""Lane A round 2 validation checks on the generated tables.

Checks: row-table cardinalities and internal count consistency; rho reproduction from
the arm-pair rows; m6b reproduction; boundary reconciliation against the round-1
HiC-Pro series; Lane C clean-arm sensitivity reproduction; overhang arithmetic; MAPQ
and arm agreement in the matched boundary universe.

Output: tables/r2_validation.tsv
"""
import csv, os, sys
import numpy as np
from scipy.stats import rankdata, spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
OUT = os.path.join(LANE, "tables")
sys.path.insert(0, HERE)
import r2_lib as L

checks = []


def add(name, value, expected, ok):
    checks.append(dict(check=name, value=str(value), expected=str(expected),
                       passed="1" if ok else "0"))


def main():
    rows = list(csv.DictReader(open(f"{OUT}/r2_armpair_rows.tsv"), delimiter="\t"))
    add("armpair_rows_n", len(rows), 9030, len(rows) == 9030)
    per = {}
    for r in rows:
        per[(r["genome"], r["window"])] = per.get((r["genome"], r["window"]), 0) + 1
    exp_per = {"CHM13": 486, "HG002": 517, "HG00658": 517, "NA19036": 456,
               "HG02148": 517, "HG02559": 517}
    ok = all(per[(g, w)] == exp_per[g] for g in L.GEN for w in L.WINDOWS)
    add("armpair_rows_per_genome_window", len(per), "18 cells with expected pair counts", ok)

    bad_sum = 0
    bad_zero = 0
    for r in rows:
        n = int(r["n_contacts"])
        bad_sum += int(int(r["n_same_dir"]) + int(r["n_opp_dir"]) != n)
        bad_sum += int(int(r["n_mapq0"]) + int(r["n_mapq1"]) + int(r["n_mapq2plus"]) != n)
        bad_sum += int(int(r["n_margin0"]) + int(r["n_margin1"]) + int(r["n_margin2"]) +
                       int(r["n_margin3_8"]) + int(r["n_margin9"]) != n)
        m3 = int(r["n_m3"])
        bad_sum += int(int(r["n_m3_mapq0"]) + int(r["n_m3_mapq1"]) +
                       int(r["n_m3_mapq2plus"]) != m3)
        bad_sum += int(int(r["n_m3_same_dir"]) + int(r["n_m3_opp_dir"]) != m3)
        bad_zero += int(int(r["zero_all"]) != (n == 0))
        bad_zero += int(int(r["zero_m3"]) != (m3 == 0))
    add("armpair_rows_count_identities_violations", bad_sum, 0, bad_sum == 0)
    add("armpair_rows_zero_flag_violations", bad_zero, 0, bad_zero == 0)

    # rho reproduction from row table vs stratum summary (all stratum)
    summ = {}
    for r in csv.DictReader(open(f"{OUT}/r2_stratum_summary.tsv"), delimiter="\t"):
        if r["armset"] == "clean" and r["stratum"] == "all" and r["stat"] in L.GEN:
            summ[(r["stat"], r["window"])] = float(r["rho_weighted_full"])
    maxdiff = 0.0
    for g in L.GEN:
        for w in L.WINDOWS:
            rr = [r for r in rows if r["genome"] == g and r["window"] == w]
            sim = np.array([float(r["similarity"]) for r in rr])
            mc = np.array([float(r["matrix_contact"]) for r in rr])
            rho = spearmanr(sim, mc)[0]
            maxdiff = max(maxdiff, abs(rho - summ[(g, w)]))
    add("rowtable_rho_vs_summary_max_abs_diff", f"{maxdiff:.3g}", "<1e-9", maxdiff < 1e-9)

    # m6b reproduction
    mx = 0.0; nv = 0
    for r in csv.DictReader(open(f"{OUT}/r2_m6b_verify.tsv"), delimiter="\t"):
        nv += 1
        mx = max(mx, abs(float(r["diff"])))
    add("m6b_rows_compared", nv, 64, nv == 64)
    add("m6b_max_abs_diff", f"{mx:.3g}", "<=5e-5 (m6b printed precision)",
        mx <= 5e-5 + 1e-12)

    # boundary reconciliation vs round-1 HiC-Pro series
    br = list(csv.DictReader(open(f"{OUT}/r2_boundary_convention_compare.tsv"), delimiter="\t"))
    mxb = max(abs(float(r["diff_vs_round1"])) for r in br)
    add("boundary_hicpro_vs_round1_max_abs_diff", f"{mxb:.3g}", "0", mxb < 1e-12)
    add("boundary_compare_rows", len(br), 20, len(br) == 20)
    bsum = list(csv.DictReader(open(f"{OUT}/r2_boundary_summary.tsv"), delimiter="\t"))
    add("boundary_matched_end_arm_mismatch", sum(int(r["end_or_arm_mismatch"]) for r in bsum),
        0, all(int(r["end_or_arm_mismatch"]) == 0 for r in bsum))
    add("boundary_matched_mapq_mismatch", sum(int(r["mapq_mismatch"]) for r in bsum),
        0, all(int(r["mapq_mismatch"]) == 0 for r in bsum))
    bred = list(csv.DictReader(open(f"{OUT}/r2_boundary_reconcile_reads.tsv"), delimiter="\t"))
    add("boundary_reads_n", len(bred), 8, len(bred) == 8)
    add("boundary_clean_reads_n", sum(int(r["clean_pair"]) for r in bred), 2,
        sum(int(r["clean_pair"]) for r in bred) == 2)
    # canonical clean margin-3 values (HG002)
    row_h3 = [r for r in br if r["genome"] == "HG002" and r["armset"] == "clean"
              and r["margin"] == "3"][0]
    add("hg002_clean_m3_hicpro_places",
        f"{row_h3['n_hic_in']}/{row_h3['n_places_in']} rho {row_h3['rho_hic']}/{row_h3['rho_places']}",
        "882/884; 0.143344/0.145532",
        row_h3["n_hic_in"] == "882" and row_h3["n_places_in"] == "884" and
        abs(float(row_h3["rho_hic"]) - 0.143344) < 1e-5 and
        abs(float(row_h3["rho_places"]) - 0.145532) < 1e-5)

    # Lane C clean-arm sensitivity reproduction (unfiltered HiC-Pro)
    cv = {}
    for r in csv.DictReader(open(f"{OUT}/r2_cleanarm_convention_verify.tsv"), delimiter="\t"):
        cv[(r["genome"], r["armset"])] = float(r["rho"])
    cpath = "/home/erikg/phrs/reconciliation/lanes/C/tables/cleanarm_sensitivity.tsv"
    if os.path.exists(cpath):
        cvals = {}
        for r in csv.DictReader(open(cpath), delimiter="\t"):
            cvals[(r["genome"], r["analysis"])] = float(r["real_rho"])
        pairs = [("CHM13", "clean", "clean_arms_all"),
                 ("HG002", "clean", "clean_arms_all"),
                 ("CHM13", "clean_no5q", "clean_arms_no_partial_PHR"),
                 ("HG002", "clean_no5q", "clean_arms_no_partial_PHR")]
        mxc = max(abs(cv[(g, a)] - cvals[(g, an)]) for g, a, an in pairs)
        add("laneC_cleanarm_reproduction_max_abs_diff", f"{mxc:.3g}", "<=1e-6 (C table 6 decimals)",
            mxc <= 1e-6)
    else:
        add("laneC_cleanarm_reproduction", "missing", "available", False)

    # overhang arithmetic and the CHM13 chr11_p example
    ov = list(csv.DictReader(open(f"{OUT}/r2_overhang_by_end.tsv"), delimiter="\t"))
    add("overhang_ends_n", len(ov), 381, len(ov) == 381)
    bad_ov = sum(1 for r in ov if int(r["phr_side_overhang_bp"]) +
                 int(r["far_side_overhang_bp"]) != 50000)
    add("overhang_sum_not_50000", bad_ov, 0, bad_ov == 0)
    ex = [r for r in ov if r["genome"] == "CHM13" and r["end"] == "chr11_p"][0]
    add("chm13_chr11_p_overhang", f"{ex['phr_side_overhang_bp']}/{ex['far_side_overhang_bp']}",
        "36736/13264", ex["phr_side_overhang_bp"] == "36736" and
        ex["far_side_overhang_bp"] == "13264")

    # arm-set membership: Xq kept, Xp excluded, partial arms present
    mem = {}
    for r in csv.DictReader(open(f"{OUT}/r2_armset_membership.tsv"), delimiter="\t"):
        mem[(r["genome"], r["armset"])] = r["arms"].split(",") if r["arms"] else []
    ok = True
    for g in L.GEN:
        clean = set(mem[(g, "clean")])
        ok &= ("chrX_q" in clean) and ("chrX_p" not in clean)
        ok &= all(a not in clean for a in L.EXCLUDED[g])
        ok &= all(a in clean for a in L.PARTIAL[g] - L.EXCLUDED[g])
        ok &= not (set(mem[(g, "clean_noXq")]) & {"chrX_q", "chrY_q"})
        ok &= not (set(mem[(g, "clean_noPartial")]) & L.PARTIAL[g])
    add("armset_membership_rules", "checked 6 genomes", "Xq kept, Xp/100%-PHR removed, partial kept in clean",
        bool(ok))

    with open(f"{OUT}/r2_validation.tsv", "w") as f:
        f.write("check\tvalue\texpected\tpassed\n")
        for c in checks:
            f.write(f"{c['check']}\t{c['value']}\t{c['expected']}\t{c['passed']}\n")
    nfail = sum(1 for c in checks if c["passed"] != "1")
    print("checks:", len(checks), "failed:", nfail)
    for c in checks:
        print(("PASS " if c["passed"] == "1" else "FAIL "), c["check"], "=", c["value"],
              "expected", c["expected"])
    sys.exit(1 if nfail else 0)


if __name__ == "__main__":
    main()
