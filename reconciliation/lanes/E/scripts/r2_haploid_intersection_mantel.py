#!/usr/bin/env python3
"""Round-2 Q1: compare b6remap/contact* and nocontact/contact_* on identical
positive-exposure arm-pair intersections, retaining valid zero-contact cells.

For every real haploid contact variant and the matching contact-free simulation
(far/near, and the same satellite threshold), restrict both maps to the arm pairs
that have positive bin-pair exposure (hic_bins > 0) in BOTH tables.  Arm-level
contact is the mean of hic_contact_norm over the sequence rows of the arm pair
(the definition of haploid_null_mantel.py).  Zero-contact pairs are kept.

Writes:
  tables/r2_haploid_intersection_mantel.tsv  one row per variant/stage/res/pair_kind
  tables/r2_haploid_intersection_pairs.tsv   per-pair values on each intersection
"""
import collections, csv, os
import numpy as np
from scipy.stats import rankdata

B = "/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap"
TAB = "tables"
STAGES = ["leptotene", "zygotene", "pachytene", "diplotene"]
RES = [20000, 50000]

# (real label, real dir, null label, null dir, sat threshold)
VARIANTS = [
    ("haploid_contact_nomask", f"{B}/contact", "contactfree_far", f"{B}/nocontact/contact_far", "none"),
    ("haploid_contact_nomask", f"{B}/contact", "contactfree_near", f"{B}/nocontact/contact_near", "none"),
    ("haploid_contact_raw", f"{B}/contact_raw", "contactfree_far", f"{B}/nocontact/contact_far", "none"),
    ("haploid_contact_raw", f"{B}/contact_raw", "contactfree_near", f"{B}/nocontact/contact_near", "none"),
    ("haploid_contact_conv", f"{B}/contact_conv", "contactfree_far", f"{B}/nocontact/contact_far", "none"),
    ("haploid_contact_conv", f"{B}/contact_conv", "contactfree_near", f"{B}/nocontact/contact_near", "none"),
    ("haploid_contact_sat0.25", f"{B}/contact_sat0.25", "contactfree_far_sat0.25", f"{B}/nocontact/contact_far_sat0.25", "0.25"),
    ("haploid_contact_sat0.25", f"{B}/contact_sat0.25", "contactfree_near_sat0.25", f"{B}/nocontact/contact_near_sat0.25", "0.25"),
    ("haploid_contact_sat0.5", f"{B}/contact_sat0.5", "contactfree_far_sat0.5", f"{B}/nocontact/contact_far_sat0.5", "0.50"),
    ("haploid_contact_sat0.5", f"{B}/contact_sat0.5", "contactfree_near_sat0.5", f"{B}/nocontact/contact_near_sat0.5", "0.50"),
    ("haploid_contact_sat0.9", f"{B}/contact_sat0.9", "contactfree_far_sat0.9", f"{B}/nocontact/contact_far_sat0.9", "0.90"),
    ("haploid_contact_sat0.9", f"{B}/contact_sat0.9", "contactfree_near_sat0.9", f"{B}/nocontact/contact_near_sat0.9", "0.90"),
]


def read_dist(p):
    rows = [l.rstrip("\n").split("\t") for l in open(p)]
    arms = rows[0][1:]
    d = {}
    for r in rows[1:]:
        for b, v in zip(arms, r[1:]):
            if v not in ("", "NA", "nan"):
                d[tuple(sorted((r[0], b)))] = float(v)
    return arms, d


def read_contact_arm(p):
    """Arm-pair -> (mean hic_contact_norm, sum bins, n_seq rows), rows with hic_bins>0 only."""
    acc = collections.defaultdict(list)
    n_bins0 = 0
    with open(p) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["arm_a"] == r["arm_b"]:
                continue
            nb = int(r.get("hic_bins") or 0)
            if nb <= 0:
                n_bins0 += 1
                continue
            v = r.get("hic_contact_norm")
            if v in (None, ""):
                v = r.get("hic_contact_raw")
            if v in (None, ""):
                continue
            acc[tuple(sorted((r["arm_a"], r["arm_b"])))].append((float(v), nb))
    out = {}
    for k, vals in acc.items():
        out[k] = (float(np.mean([v for v, _ in vals])), int(sum(nb for _, nb in vals)), len(vals))
    return out, n_bins0


def mantel(x, y, perms=10000, seed=7, chunk=2000):
    x = np.asarray(x, float); y = np.asarray(y, float)
    if len(x) < 5 or len(set(x)) < 2 or len(set(y)) < 2:
        return None
    rx = rankdata(x); ry = rankdata(y)
    rxc = rx - rx.mean(); ryc = ry - ry.mean()
    den = np.sqrt(np.dot(rxc, rxc) * np.dot(ryc, ryc))
    if den == 0:
        return None
    obs = float(np.dot(rxc, ryc) / den)
    rng = np.random.default_rng(seed); cnt = 0; null = []
    n = len(rxc)
    done = 0
    while done < perms:
        m = min(chunk, perms - done)
        idx = np.argsort(rng.random((m, n)), axis=1)
        vals = (ryc[idx] @ rxc) / den
        null.append(vals)
        cnt += int((vals >= obs).sum())
        done += m
    null = np.concatenate(null)
    lo, hi = np.percentile(null, [2.5, 97.5])
    return obs, (cnt + 1) / (perms + 1), float(lo), float(hi)


def main():
    os.makedirs(TAB, exist_ok=True)
    arms, dist = read_dist(f"{B}/phr_1Mb/similarity_1Mb/mouse.dist_matrix.tsv")
    rows = []
    pair_rows = []
    cache = {}

    def get(path):
        if path not in cache:
            cache[path] = read_contact_arm(path)
        return cache[path]

    null_files = {}
    for _, _, nlabel, ndir, _ in VARIANTS:
        if nlabel in null_files:
            continue
        base = "far" if "far" in nlabel else "near"
        null_files[nlabel] = {res: f"{ndir}/mouse_{base}_phr_{res}bp_seqlevel.tsv" for res in RES}

    for real_label, rdir, null_label, ndir, sat in VARIANTS:
        for res in RES:
            for stage in STAGES:
                rf = f"{rdir}/mouse_{stage}_phr_{res}bp_seqlevel.tsv"
                if not os.path.exists(rf):
                    continue
                nf = f"{ndir}/mouse_{'far' if 'far' in ndir else 'near'}_phr_{res}bp_seqlevel.tsv"
                if not os.path.exists(nf):
                    print("missing", nf); continue
                R, nb0r = get(rf)
                N, nb0n = get(nf)
                shared = sorted(set(R) & set(N))  # both positive exposure by construction
                # also require positive bins explicitly
                shared = [k for k in shared if R[k][1] > 0 and N[k][1] > 0]
                all_real_keys = sorted(R)
                base_keys = [k for k in all_real_keys if k in dist]
                sh_keys = [k for k in shared if k in dist]
                kind = lambda k: "".join(sorted((k[0][-1], k[1][-1])))
                for pt in ("all", "pp", "pq", "qq"):
                    kk = sh_keys if pt == "all" else [k for k in sh_keys if kind(k) == pt]
                    if len(kk) < 5:
                        rows.append(dict(real_variant=real_label, null_variant=null_label, sat_threshold=sat,
                                         res_kb=res // 1000, stage=stage, pair_kind=pt,
                                         n_arm_pairs=len(kk), n_arms=len({a for k in kk for a in k}),
                                         n_nonzero_real=sum(R[k][0] > 0 for k in kk),
                                         n_nonzero_null=sum(N[k][0] > 0 for k in kk),
                                         n_zero_in_both=sum(R[k][0] == 0 and N[k][0] == 0 for k in kk),
                                         n_sim_gt0=int(sum(1 - dist[k] > 0 for k in kk)),
                                         rho_real="", p_real="", rho_null="", p_null="",
                                         rho_real_full_set="", n_real_full_set=len(base_keys),
                                         null_repeated_across_stages=1))
                        continue
                    x = [1 - dist[k] for k in kk]
                    yr = [R[k][0] for k in kk]
                    yn = [N[k][0] for k in kk]
                    rr = mantel(x, yr)
                    rn = mantel(x, yn)
                    # real rho on its full own table (for the reader to see the universe effect)
                    full_rr = mantel([1 - dist[k] for k in base_keys], [R[k][0] for k in base_keys]) if len(base_keys) >= 5 else None
                    rows.append(dict(
                        real_variant=real_label, null_variant=null_label, sat_threshold=sat,
                        res_kb=res // 1000, stage=stage, pair_kind=pt,
                        n_arm_pairs=len(kk), n_arms=len({a for k in kk for a in k}),
                        n_nonzero_real=int(sum(v > 0 for v in yr)),
                        n_nonzero_null=int(sum(v > 0 for v in yn)),
                        n_zero_in_both=int(sum(v == 0 and w == 0 for v, w in zip(yr, yn))),
                        n_sim_gt0=int(sum(v > 0 for v in x)),
                        rho_real=round(rr[0], 4) if rr else "",
                        p_real=rr[1] if rr else "",
                        rho_null=round(rn[0], 4) if rn else "",
                        p_null=rn[1] if rn else "",
                        rho_real_full_set=round(full_rr[0], 4) if full_rr else "",
                        n_real_full_set=len(base_keys),
                        null_repeated_across_stages=1,
                    ))
                    if pt == "all":
                        for k in shared:
                            if k not in dist:
                                continue
                            pair_rows.append(dict(
                                real_variant=real_label, null_variant=null_label, sat_threshold=sat,
                                res_kb=res // 1000, stage=stage,
                                arm_a=k[0], arm_b=k[1], pair_kind=kind(k),
                                similarity=round(1 - dist[k], 6),
                                real_contact=round(R[k][0], 10), real_bins=R[k][1], real_nseq=R[k][2],
                                null_contact=round(N[k][0], 10), null_bins=N[k][1], null_nseq=N[k][2],
                                real_nonzero=int(R[k][0] > 0), null_nonzero=int(N[k][0] > 0),
                            ))
    cols = ["real_variant", "null_variant", "sat_threshold", "res_kb", "stage", "pair_kind",
            "n_arm_pairs", "n_arms", "n_nonzero_real", "n_nonzero_null", "n_zero_in_both",
            "n_sim_gt0", "rho_real", "p_real", "rho_null", "p_null",
            "rho_real_full_set", "n_real_full_set", "null_repeated_across_stages"]
    with open(f"{TAB}/r2_haploid_intersection_mantel.tsv", "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in rows:
            o.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    pcols = ["real_variant", "null_variant", "sat_threshold", "res_kb", "stage", "arm_a", "arm_b",
             "pair_kind", "similarity", "real_contact", "real_bins", "real_nseq",
             "null_contact", "null_bins", "null_nseq", "real_nonzero", "null_nonzero"]
    with open(f"{TAB}/r2_haploid_intersection_pairs.tsv", "w") as o:
        o.write("\t".join(pcols) + "\n")
        for r in pair_rows:
            o.write("\t".join(str(r.get(c, "")) for c in pcols) + "\n")
    print("wrote", len(rows), "summary rows,", len(pair_rows), "pair rows")
    # null tables are a single map reused for every real stage; record that fact
    with open(f"{TAB}/r2_haploid_null_stage_check.tsv", "w") as o:
        o.write("null_variant\tres_kb\tfile\texists\tstages_reused\n")
        for nlabel in sorted(null_files):
            for res in RES:
                fp = null_files[nlabel][res]
                o.write(f"{nlabel}\t{res // 1000}\t{fp}\t{int(os.path.exists(fp))}\t4\n")


if __name__ == "__main__":
    main()
