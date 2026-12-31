#!/usr/bin/env python3
"""Lane A: assemble the machine-readable sequential bridge and the attrition decomposition."""
import csv, os

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
OUTDIR = os.path.join(LANE, "tables")
LABEL = {0: "all", 1: "no_acrocentric_p", 2: "no_acrocentric_and_XY", 3: "clean", 4: "clean_no_XY"}
CUMULATIVE = ["pub_bins_all", "ex_all", "ex_readable", "ex_edits10", "ex_nooverlap",
              "ex_nocopies", "ex_margin0", "ex_margin1", "ex_margin2", "ex_margin3", "ex_margin9"]


def main():
    rows = []
    for G in ("CHM13", "HG002"):
        for res in (50000, 20000, 10000):
            p = f"{OUTDIR}/bridge_{G}_{res}.tsv"
            if not os.path.exists(p):
                continue
            for r in csv.DictReader(open(p), delimiter="\t"):
                r["armset_label"] = LABEL[int(r["armset"])]
                rows.append(r)
    hdr = ["genome", "res", "armset", "armset_label", "step", "pairs_universe", "pairs_step",
           "pairs_weight", "n_arms", "n_pairs", "n_empty_pairs", "n_arms_no_contact", "rho",
           "p_perm", "boot_lo", "boot_hi", "BW_754", "cls_pairs_low", "cls_pairs_third",
           "cls_pairs_top", "kept_low", "kept_third", "kept_top"]
    with open(f"{OUTDIR}/series_bridge.tsv", "w") as f:
        f.write("\t".join(hdr) + "\n")
        for r in rows:
            f.write("\t".join(str(r[k]) for k in hdr) + "\n")
    print("wrote series_bridge.tsv rows", len(rows))

    # compact 50 kb table of the cumulative chain + standalone filter rows for all / clean / clean_no_XY
    idx = {(r["genome"], int(r["res"]), int(r["armset"]), r["step"]): r for r in rows}
    compact = ["pub_bins_all", "ex_all", "ex_readable", "ex_f_mapq2_alone", "ex_f_edits10_alone",
               "ex_f_nooverlap_alone", "ex_f_nocopies_alone", "ex_f_margin0_alone",
               "ex_margin1", "ex_margin2", "ex_margin3", "ex_margin9",
               "ex_edits10", "ex_nooverlap", "ex_nocopies", "ex_margin0",
               "ex_mapq2_edits10", "ex_mapq2_margin3", "ex_mapq2_margin9"]
    with open(f"{OUTDIR}/series_bridge_50kb_compact.tsv", "w") as f:
        f.write("\t".join(hdr) + "\n")
        for G in ("CHM13", "HG002"):
            for a in (0, 1, 2, 3, 4):
                for s in compact:
                    r = idx.get((G, 50000, a, s))
                    if r is None:
                        continue
                    f.write("\t".join(str(r[k]) for k in hdr) + "\n")
    print("wrote series_bridge_50kb_compact.tsv")

    # attrition decomposition of the cumulative chain at 50 kb, all arms and clean arms
    att = []
    transitions = [("pub_bins_all", "ex_all", "bins overlapping window -> exact 100 kb window (both mates inside)"),
                   ("ex_all", "ex_readable", "not in reads table (both mates)"),
                   ("ex_readable", "ex_edits10", "own edits > 10"),
                   ("ex_edits10", "ex_nooverlap", "mates overlap"),
                   ("ex_nooverlap", "ex_nocopies", "copy of a molecule"),
                   ("ex_nocopies", "ex_margin0", "no single-chromosome place (not in places table)"),
                   ("ex_margin0", "ex_margin1", "margin < 1"),
                   ("ex_margin1", "ex_margin2", "margin = 1"),
                   ("ex_margin2", "ex_margin3", "margin = 2"),
                   ("ex_margin3", "ex_margin9", "margin 3 to 8")]
    for G in ("CHM13", "HG002"):
        for a in (0, 3, 4):
            for s0, s1, why in transitions:
                r0 = idx.get((G, 50000, a, s0)); r1 = idx.get((G, 50000, a, s1))
                if r0 is None or r1 is None:
                    continue
                dstep = int(r0["pairs_step"]) - int(r1["pairs_step"])
                dweight = int(r0["pairs_weight"]) - int(r1["pairs_weight"])
                dlow = int(r0["kept_low"]) - int(r1["kept_low"])
                dthird = int(r0["kept_third"]) - int(r1["kept_third"])
                dtop = int(r0["kept_top"]) - int(r1["kept_top"])
                att.append(dict(genome=G, armset=a, armset_label=LABEL[a], from_step=s0, to_step=s1,
                                why=why, pairs_before=r0["pairs_step"], pairs_after=r1["pairs_step"],
                                pairs_lost=dstep, weight_lost=dweight,
                                n_empty_pairs_before=r0["n_empty_pairs"], n_empty_pairs_after=r1["n_empty_pairs"],
                                rho_before=r0["rho"], rho_after=r1["rho"],
                                lost_class_low=dlow, lost_class_third=dthird, lost_class_top=dtop))
    hdr2 = list(att[0].keys())
    with open(f"{OUTDIR}/attrition_50kb.tsv", "w") as f:
        f.write("\t".join(hdr2) + "\n")
        for r in att:
            f.write("\t".join(str(r[k]) for k in hdr2) + "\n")
    print("wrote attrition_50kb.tsv rows", len(att))


if __name__ == "__main__":
    main()
