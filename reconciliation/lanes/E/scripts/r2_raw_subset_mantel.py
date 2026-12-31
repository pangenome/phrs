#!/usr/bin/env python3
"""Round-2 fix for the haploid raw-read subset Mantel table.

build_arm_reconciliation.py divided raw contact counts by an exposure product and
set the rate to 0 when that product was 0.  Five shared p arms
(chr16_p, chr3_p, chr5_p, chr6_p, chr8_p) have zero bins retained at the 50%
satellite threshold, so 118 of the 319 shared arm pairs had structurally
undefined bin50keep rates.  Here any arm pair with zero retained-bin exposure is
dropped for that subset, zero-contact cells with positive exposure are retained,
and the table is recomputed for all subsets and both the 319-pair universe and
the masked-arms-only universe (arms present in sat.chrom.bed, i.e. excluding
chrX_p/chrX_q/chrY_q).

Writes tables/r2_raw_subset_mantel.tsv and tables/r2_qq_shared_counts.tsv.
"""
import collections, csv, json, os
import numpy as np
from scipy.stats import rankdata

M = "/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask"
SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
WORK = "work"
TAB = "tables"
STAGES = ["leptotene", "zygotene", "pachytene", "diplotene"]
MAPS = [f"{s}_rep{r}" for s in STAGES for r in (1, 2)]


def read_dist(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path)]
    arms = rows[0][1:]
    d = {}
    for r in rows[1:]:
        for b, v in zip(arms, r[1:]):
            if v not in ("", "NA", "nan"):
                d[tuple(sorted((r[0], b)))] = float(v)
    return arms, d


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
    n = len(rxc); done = 0
    while done < perms:
        m = min(chunk, perms - done)
        idx = np.argsort(rng.random((m, n)), axis=1)
        vals = (ryc[idx] @ rxc) / den
        null.append(vals); cnt += int((vals >= obs).sum()); done += m
    null = np.concatenate(null)
    return obs, (cnt + 1) / (perms + 1), float(np.percentile(null, 2.5)), float(np.percentile(null, 97.5))


def load_haploid_exposure():
    dom = {}
    for l in open(f"{SIM}/mouse_null.domains.tsv"):
        if l.startswith("end"): continue
        c = l.rstrip("\n").split("\t")
        dom[c[0]] = dict(chrom=c[1], arm=c[2], start=int(c[3]), end=int(c[4]))
    chrom_sizes = {l.split()[0]: int(l.split()[1]) for l in
                   open("/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap/index_b6xym/chrom.sizes")}
    iv = collections.defaultdict(list)
    for l in open(f"{M}/mask/sat.chrom.bed"):
        c, s, e = l.split()[:3]; iv[c].append((int(s), int(e)))
    res = 20000
    exp = {}
    for e, d in dom.items():
        cc = d["chrom"]; nb = (chrom_sizes[cc] + res - 1) // res
        cov = [0] * nb
        for s, en in iv.get(cc, ()):
            b0 = s // res; b1 = min(nb - 1, (en - 1) // res)
            for b in range(b0, b1 + 1):
                bs, be = b * res, min(chrom_sizes[cc], (b + 1) * res)
                cov[b] += max(0, min(en, be) - max(s, bs))
        frac = [x / res for x in cov]
        b0, b1 = d["start"] // res, (d["end"] - 1) // res
        bins = range(b0, b1 + 1)
        exp[e] = dict(nbins=b1 - b0 + 1,
                      keep25=sum(1 for b in bins if frac[b] < 0.25),
                      keep50=sum(1 for b in bins if frac[b] < 0.50),
                      keep90=sum(1 for b in bins if frac[b] < 0.90),
                      has_mask=cc in iv, chrom=cc)
    return exp


def main():
    os.makedirs(TAB, exist_ok=True)
    arms, dist = read_dist(f"{M}/gate/mouse.dist_matrix.tsv")
    exp = load_haploid_exposure()
    # raw counters combined over replicates exactly as build_arm_reconciliation.py
    RA = collections.defaultdict(collections.Counter)
    for m in MAPS:
        d = json.load(open(f"{WORK}/{m}.json")); st = d["stage"]
        for k, v in d["arm"].items():
            _, ap, sub = k.split("\t")
            RA[(st, ap, sub)].update(v)
    shared_arms = sorted(set(exp) & set(arms))
    shared_keys = [(a, b) for i, a in enumerate(shared_arms) for b in shared_arms[i + 1:]
                   if a[:-2] != b[:-2]]
    masked_arms = [a for a in shared_arms if exp[a]["has_mask"]]
    masked_keys = [(a, b) for i, a in enumerate(masked_arms) for b in masked_arms[i + 1:]
                   if a[:-2] != b[:-2]]

    # subset -> (arm counter subset, getter, exposure kind)
    sub_defs = {
        "all": ("all", lambda c: c.get("contacts", 0), "nbins"),
        "bin50keep": ("bin50keep", lambda c: c.get("contacts", 0), "keep50"),
        "bin50drop": ("bin50drop", lambda c: c.get("contacts", 0), "drop50"),
        "bin25keep": ("bin25keep", lambda c: c.get("contacts", 0), "keep25"),
        "bin90keep": ("bin90keep", lambda c: c.get("contacts", 0), "keep90"),
        "certain": ("certain", lambda c: c.get("contacts", 0), "nbins"),
        "strict": ("strict", lambda c: c.get("contacts", 0), "nbins"),
        "both_on_satellite": ("all", lambda c: c.get("both_sat", 0), "nbins"),
        "not_both_on_satellite": ("all", lambda c: c.get("contacts", 0) - c.get("both_sat", 0), "nbins"),
        "same_direction_telomere": ("all", lambda c: c.get("same_dir", 0), "nbins"),
        "opposite_direction_telomere": ("all", lambda c: c.get("contacts", 0) - c.get("same_dir", 0), "nbins"),
        "bin50keep_not_both_sat": ("bin50keep", lambda c: c.get("contacts", 0) - c.get("both_sat", 0), "keep50"),
        "bin50keep_same_direction": ("bin50keep", lambda c: c.get("same_dir", 0), "keep50"),
        "bin50keep_opposite_direction": ("bin50keep", lambda c: c.get("contacts", 0) - c.get("same_dir", 0), "keep50"),
        "bin50keep_near1k_not_both_sat": ("bin50keep", lambda c: c.get("near1k_not_both", 0), "keep50"),
        "bin50keep_near1k_same_direction": ("bin50keep", lambda c: c.get("same_dir_near1k_not_both", 0), "keep50"),
    }

    def exposure(k, kind):
        a, b = k
        if kind == "nbins": return exp[a]["nbins"] * exp[b]["nbins"]
        if kind == "keep50": return exp[a]["keep50"] * exp[b]["keep50"]
        if kind == "keep25": return exp[a]["keep25"] * exp[b]["keep25"]
        if kind == "keep90": return exp[a]["keep90"] * exp[b]["keep90"]
        if kind == "drop50": return exp[a]["nbins"] * exp[b]["nbins"] - exp[a]["keep50"] * exp[b]["keep50"]
        raise ValueError(kind)

    rows = []
    for universe, keys0 in [("all_319", shared_keys), ("masked_arms", masked_keys)]:
        for st in STAGES:
            for label, (sub, fn, kind) in sub_defs.items():
                y = []; kept = []; dropped = []
                for k in keys0:
                    den = exposure(k, kind)
                    if den <= 0:
                        dropped.append(k); continue
                    ap = f"{k[0]}--{k[1]}"
                    val = fn(RA.get((st, ap, sub), {}))
                    y.append(val / den); kept.append(k)
                x = [1 - dist[k] for k in kept]
                res = mantel(x, y)
                if res is None:
                    rows.append(dict(universe=universe, stage=st, subset=label,
                                     n_arm_pairs=len(kept), n_dropped_zero_exposure=len(dropped),
                                     n_nonzero_pairs=int(sum(v > 0 for v in y)),
                                     raw_contacts_sum=int(sum(fn(RA.get((st, f"{k[0]}--{k[1]}", sub), {})) for k in kept)),
                                     n_sim_gt0=int(sum(v > 0 for v in x)),
                                     rho="", p_perm="", ci_lo="", ci_hi=""))
                    continue
                obs, p, lo, hi = res
                rows.append(dict(universe=universe, stage=st, subset=label,
                                 n_arm_pairs=len(kept), n_dropped_zero_exposure=len(dropped),
                                 n_nonzero_pairs=int(sum(v > 0 for v in y)),
                                 raw_contacts_sum=int(sum(fn(RA.get((st, f"{k[0]}--{k[1]}", sub), {})) for k in kept)),
                                 n_sim_gt0=int(sum(v > 0 for v in x)),
                                 rho=round(obs, 4), p_perm=p, ci_lo=round(lo, 4), ci_hi=round(hi, 4)))
    cols = ["universe", "stage", "subset", "n_arm_pairs", "n_dropped_zero_exposure", "n_nonzero_pairs",
            "raw_contacts_sum", "n_sim_gt0", "rho", "p_perm", "ci_lo", "ci_hi"]
    with open(f"{TAB}/r2_raw_subset_mantel.tsv", "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in rows:
            o.write("\t".join(str(r[c]) for c in cols) + "\n")

    # q-q shared pair counts (the 6 q ends shared by haploid and diploid universes)
    hap_q = sorted(a for a in shared_arms if a.endswith("_q"))
    qq_rows = []
    for i, a in enumerate(hap_q):
        for b in hap_q[i + 1:]:
            if a[:-2] == b[:-2]: continue
            ap = f"{a}--{b}"
            row = dict(arm_a=a, arm_b=b)
            for st in STAGES:
                row[f"raw_{st}"] = RA.get((st, ap, "all"), {}).get("contacts", 0)
                row[f"same_dir_{st}"] = RA.get((st, ap, "all"), {}).get("same_dir", 0)
                row[f"certain_{st}"] = RA.get((st, ap, "certain"), {}).get("contacts", 0)
            qq_rows.append(row)
    qcols = ["arm_a", "arm_b"] + [f"{p}_{st}" for p in ("raw", "same_dir", "certain") for st in STAGES]
    with open(f"{TAB}/r2_qq_shared_counts.tsv", "w") as o:
        o.write("\t".join(qcols) + "\n")
        for r in qq_rows:
            o.write("\t".join(str(r[c]) for c in qcols) + "\n")
    print("rows", len(rows), "shared q-q pairs", len(qq_rows))
    for st in STAGES:
        print(st, "qq shared raw", sum(r[f"raw_{st}"] for r in qq_rows))
    for label in ("bin50keep", "bin50keep_same_direction"):
        for r in rows:
            if r["universe"] == "all_319" and r["stage"] == "leptotene" and r["subset"] == label:
                print(label, r)


if __name__ == "__main__":
    main()
