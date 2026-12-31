#!/usr/bin/env python3
"""Lane A round 2 step 3: Xq and partial-overlap arm sensitivity (places convention).

Armsets: all arms present in the genome; clean (arms whose 100-kb flank is 100% PHR in
the 5-Mb call excluded); clean without Xq/Yq; clean without chr5_q; clean without every
partial-overlap arm (0 < cov_pct < 100: chr5_q in five genomes, chr19_q in HG02559);
clean without both Xq/Yq and partial-overlap arms.

For the key strata (all, margin>=3, MAPQ=0, MAPQ>=1, direction, and well-placed
MAPQ>=1 direction cells) and all three distance windows this writes rho, counts,
occupancy and the delta against the clean arm set.

Outputs:
  tables/r2_armset_sensitivity.tsv
  tables/r2_armset_membership.tsv
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
OUT = os.path.join(LANE, "tables")
sys.path.insert(0, HERE)
import r2_lib as L

ARMSETS = ("all", "clean", "clean_noXq", "clean_no5q", "clean_noPartial",
           "clean_noXq_noPartial")
STRATA = [
    ("all", lambda a: np.ones(len(a), bool)),
    ("margin_ge3", lambda a: a["mg"] >= 3),
    ("m3_mapq0", lambda a: (a["mg"] >= 3) & (a["mq"] == 0)),
    ("m3_mapq_ge1", lambda a: (a["mg"] >= 3) & (a["mq"] >= 1)),
    ("m3_dir_same", lambda a: (a["mg"] >= 3) & (a["dir"] == 1)),
    ("m3_dir_opp", lambda a: (a["mg"] >= 3) & (a["dir"] == 0)),
    ("m3_mapq_ge1_dir_same", lambda a: (a["mg"] >= 3) & (a["mq"] >= 1) & (a["dir"] == 1)),
    ("m3_mapq_ge1_dir_opp", lambda a: (a["mg"] >= 3) & (a["mq"] >= 1) & (a["dir"] == 0)),
]
COLS = ["stat", "window", "armset", "stratum", "n_arms", "n_arm_pairs",
        "n_contacts_pass", "n_contacts_weight", "n_nonzero_weighted",
        "occupancy_weighted", "rho_weighted_full", "rho_weighted_nonzero",
        "rho_count_full", "ratio_top_low", "delta_rho_weighted_full_vs_clean"]


def main():
    GDS = {g: L.GenomeData(g) for g in L.GEN}
    rows = []
    mem = []
    for g in L.GEN:
        for an in ARMSETS:
            arms = GDS[g].arm_set(an)
            mem.append(dict(genome=g, armset=an, n_arms=len(arms), arms=",".join(arms)))
    for an in ARMSETS:
        for wn in L.WINDOWS:
            per = {}
            for g in L.GEN:
                gd = GDS[g]
                arms = gd.arm_set(an)
                vw = gd.view(arms)
                for sname, cond in STRATA:
                    st = gd.stats(vw, wn, cond)
                    st["n_arms"] = len(arms)
                    per[(g, sname)] = st
            for sname, _ in STRATA:
                for g in L.GEN:
                    st = per[(g, sname)]
                    r = dict(stat=g, window=wn, armset=an, stratum=sname,
                             n_arms=st["n_arms"], n_arm_pairs=st["n_arm_pairs"],
                             n_contacts_pass=st["n_contacts_pass"],
                             n_contacts_weight=st["n_contacts_weight"],
                             n_nonzero_weighted=st["n_nonzero_weighted"],
                             occupancy_weighted=st["occupancy_weighted"],
                             rho_weighted_full=st["rho_weighted_full"],
                             rho_weighted_nonzero=st["rho_weighted_nonzero"],
                             rho_count_full=st["rho_count_full"],
                             ratio_top_low=st["ratio_top_low"],
                             delta_rho_weighted_full_vs_clean="")
                    rows.append(r)
                # mean_of_six
                def mn(key):
                    return float(np.nanmean([per[(g, sname)][key] for g in L.GEN]))
                r = dict(stat="mean_of_six", window=wn, armset=an, stratum=sname,
                         n_arms="", n_arm_pairs=sum(per[(g, sname)]["n_arm_pairs"] for g in L.GEN),
                         n_contacts_pass=sum(per[(g, sname)]["n_contacts_pass"] for g in L.GEN),
                         n_contacts_weight=sum(per[(g, sname)]["n_contacts_weight"] for g in L.GEN),
                         n_nonzero_weighted=sum(per[(g, sname)]["n_nonzero_weighted"] for g in L.GEN),
                         occupancy_weighted=mn("occupancy_weighted"),
                         rho_weighted_full=mn("rho_weighted_full"),
                         rho_weighted_nonzero=mn("rho_weighted_nonzero"),
                         rho_count_full=mn("rho_count_full"),
                         ratio_top_low=mn("ratio_top_low"),
                         delta_rho_weighted_full_vs_clean="")
                rows.append(r)
        # fill deltas vs clean for each genome and mean
    # recompute deltas properly after all armsets are known
    lookup = {}
    for r in rows:
        lookup[(r["stat"], r["window"], r["armset"], r["stratum"])] = r
    for r in rows:
        b = lookup.get((r["stat"], r["window"], "clean", r["stratum"]))
        if b is not None and b is not r and r["armset"] != "clean":
            r["delta_rho_weighted_full_vs_clean"] = L.fnum(
                float(r["rho_weighted_full"]) - float(b["rho_weighted_full"]))
        elif r["armset"] == "clean":
            r["delta_rho_weighted_full_vs_clean"] = "0"
    def fmt(v):
        if isinstance(v, (int, np.integer)):
            return str(int(v))
        if isinstance(v, (float, np.floating)):
            return L.fnum(v)
        return str(v)
    with open(f"{OUT}/r2_armset_sensitivity.tsv", "w") as f:
        f.write("\t".join(COLS) + "\n")
        for r in rows:
            f.write("\t".join(fmt(r[c]) for c in COLS) + "\n")
    with open(f"{OUT}/r2_armset_membership.tsv", "w") as f:
        f.write("genome\tarmset\tn_arms\tarms\n")
        for r in mem:
            f.write(f"{r['genome']}\t{r['armset']}\t{r['n_arms']}\t{r['arms']}\n")
    print("wrote", len(rows), "sensitivity rows,", len(mem), "membership rows")
    for an in ARMSETS:
        print(an, {g: len(GDS[g].arm_set(an)) for g in L.GEN})


if __name__ == "__main__":
    main()
