#!/usr/bin/env python3
"""Arm-level reconciliation of the mouse contact matrices with read-level orientation diagnostics.

Inputs:
  - published gate distance matrix and contact tables (nomask, sat050_orig, ...)
  - b6remap haploid contact results (separate table haploid_null_mantel.tsv)
  - work/<stage>_rep{1,2}.json orientation counters from classify_mouse_map.py
  - mouse_null.domains.tsv (haploid PHR coordinates) and satmask/mask/sat.chrom.bed

Writes:
  tables/mouse_stage_reconciliation.tsv  stage-level wide reconciliation (deliverable)
  tables/satmask_leverage.tsv            pair-type, bin-count and leave-one-arm-out leverage
  tables/raw_subset_mantel.tsv           similarity vs raw-contact rates by orientation subset
  tables/armpair_orientation.tsv         per-stage arm-pair table (published + raw diagnostics)
  tables/qq_subset.tsv                   the q-q arm pairs and their orientation diagnostics
"""
import collections, csv, json, os, statistics
import numpy as np
from scipy.stats import rankdata

M = "/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask"
MROOT = "/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T"
SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
WORK = "work"
TAB = "tables"
STAGES = ["leptotene", "zygotene", "pachytene", "diplotene"]
MAPS = [f"{s}_rep{r}" for s in STAGES for r in (1, 2)]


def write_tsv(path, rows, cols):
    with open(path, "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in rows:
            o.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


def read_dist(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path)]
    arms = rows[0][1:]
    d = {}
    for r in rows[1:]:
        for b, v in zip(arms, r[1:]):
            if v not in ("", "NA", "nan"):
                d[tuple(sorted((r[0], b)))] = float(v)
    return arms, d


def read_contact_rows(path):
    """Return per-arm-pair list of rows (filtered to inter-chromosomal)."""
    acc = collections.defaultdict(list)
    for r in csv.DictReader(open(path), delimiter="\t"):
        if r["arm_a"] == r["arm_b"]:
            continue
        acc[tuple(sorted((r["arm_a"], r["arm_b"])))].append(r)
    return acc


def arm_contact_stats(acc):
    out = {}
    for k, rows in acc.items():
        norms = [float(r["hic_contact_norm"]) for r in rows if r.get("hic_contact_norm")]
        bins = [int(r["hic_bins"]) for r in rows if r.get("hic_bins")]
        out[k] = dict(contact=float(np.mean(norms)) if norms else 0.0,
                      n_phr_pairs=len(rows),
                      bins_mean=float(np.mean(bins)) if bins else 0.0,
                      bins_total=int(sum(bins)) if bins else 0)
    return out


def mantel(x, y, keys, perms=10000, seed=7):
    x = np.asarray(x, float); y = np.asarray(y, float)
    if len(x) < 5 or len(set(y)) < 2 or len(set(x)) < 2:
        return None
    rx = rankdata(x); ry = rankdata(y)
    rx = rx - rx.mean(); ry = ry - ry.mean()
    nx = np.sqrt(np.dot(rx, rx)); ny = np.sqrt(np.dot(ry, ry))
    if nx == 0 or ny == 0:
        return None
    obs = float(np.dot(rx, ry) / (nx * ny))
    rng = np.random.default_rng(seed); cnt = 0; null = np.empty(perms)
    for i in range(perms):
        v = float(np.dot(rx[rng.permutation(len(rx))], ry) / (nx * ny))
        null[i] = v; cnt += v >= obs
    lo, hi = np.percentile(null, [2.5, 97.5])
    return obs, (cnt + 1) / (perms + 1), float(lo), float(hi)


def load_sat_bins(chrom_sizes, sat_bed, res=20000):
    iv = collections.defaultdict(list)
    for l in open(sat_bed):
        c, s, e = l.split()[:3]; iv[c].append((int(s), int(e)))
    out = {}
    for cc, size in chrom_sizes.items():
        nb = (size + res - 1) // res
        cov = [0] * nb
        for s, e in iv.get(cc, ()):
            b0 = s // res; b1 = min(nb - 1, (e - 1) // res)
            for b in range(b0, b1 + 1):
                bs, be = b * res, min(size, (b + 1) * res)
                cov[b] += max(0, min(e, be) - max(s, bs))
        frac = [x / res for x in cov]
        out[cc] = {'has_mask': cc in iv,
                   'sets': {f: {b for b, v in enumerate(frac) if v >= f} for f in (0.25, 0.50, 0.90)}}
    return out


def main():
    os.makedirs(TAB, exist_ok=True)
    # published distance and contacts
    arms_gate, dist = read_dist(f"{M}/gate/mouse.dist_matrix.tsv")
    contacts = {}
    for label, cdir in [("nomask", "contact_nomask"), ("sat025_orig", "contact_sat025_origphr"),
                        ("sat050_orig", "contact_sat_origphr"), ("sat090_orig", "contact_sat090_origphr")]:
        contacts[label] = {st: arm_contact_stats(read_contact_rows(f"{M}/{cdir}/mouse_{st}_phr_20000bp_seqlevel.tsv"))
                           for st in STAGES}
    # masked-PHR variants (only 35 arm pairs / 20 kb)
    for label, cdir in [("both025", "contact_sat025_maskedphr_v3"), ("both050", "contact_sat050_maskedphr_v3"),
                        ("both090", "contact_sat090_maskedphr_v3")]:
        contacts[label] = {st: arm_contact_stats(read_contact_rows(f"{M}/{cdir}/mouse_{st}_phr_20000bp_seqlevel.tsv"))
                           for st in STAGES}
    arms_masked, dist_masked = read_dist(f"{M}/masked_v3/mouse.dist_matrix.tsv")

    # raw orientation counters combined over replicates
    RA = collections.defaultdict(collections.Counter)  # (stage, arm_pair, subset)
    for m in MAPS:
        d = json.load(open(f"{WORK}/{m}.json")); st = d["stage"]
        for k, v in d["arm"].items():
            _, ap, sub = k.split("\t")
            RA[(st, ap, sub)].update(v)
    # also combine kind-level and stage totals for the stage reconciliation table
    RS = collections.defaultdict(collections.Counter)
    RK = collections.defaultdict(collections.Counter)
    for m in MAPS:
        d = json.load(open(f"{WORK}/{m}.json")); st = d["stage"]
        for k, v in d["summary"].items():
            if k.endswith("\tall"):
                RS[st].update(v)
        for k, v in d["kind_sub"].items():
            _, kd, sub = k.split("\t")
            RK[(st, kd, sub)].update(v)

    # haploid PHR coordinates and bin exposure
    dom = {}
    for l in open(f"{SIM}/mouse_null.domains.tsv"):
        if l.startswith("end"): continue
        c = l.rstrip("\n").split("\t")
        dom[c[0]] = dict(chrom=c[1], arm=c[2], start=int(c[3]), end=int(c[4]))
    chrom_sizes = {}
    for l in open(f"{MROOT}/b6remap/index_b6xym/chrom.sizes"):
        c, n = l.split()[:2]; chrom_sizes[c] = int(n)
    satbins = load_sat_bins(chrom_sizes, f"{M}/mask/sat.chrom.bed")
    exp = {}
    for e, d in dom.items():
        cc = d["chrom"]; s0, e0 = d["start"], d["end"]
        b0, b1 = s0 // 20000, (e0 - 1) // 20000
        bins = set(range(b0, b1 + 1)); nb = len(bins)
        has = satbins[cc]["has_mask"] if cc in satbins else False
        k = {}
        for fr in (0.25, 0.50, 0.90):
            sset = satbins[cc]["sets"][fr] if cc in satbins else set()
            k[fr] = nb - len(bins & sset)
        exp[e] = dict(nbins=nb, keep25=k[0.25], keep50=k[0.50], keep90=k[0.90], has_mask=has, chrom=cc)

    raw_keys = set()
    for (st, ap, sub) in RA:
        raw_keys.add(tuple(ap.split("--")))
    gate_keys = set(dist.keys())
    shared_arms = sorted(set(dom) & set(arms_gate))
    # all inter-chromosomal arm pairs among the shared arms (zero-contact pairs included)
    shared_keys = [(a, b) for i, a in enumerate(shared_arms) for b in shared_arms[i + 1:]
                   if a[:-2] != b[:-2]]
    print("shared arms", len(shared_arms), "shared inter-chromosomal arm pairs", len(shared_keys),
          "raw observed arm pairs", len(raw_keys), "gate inter pairs", len({k for k in gate_keys if k[0] != k[1] and k[0][:-2] != k[1][:-2]}))

    # ---------- raw-subset Mantel table ----------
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
    rows = []
    for st in STAGES:
        x = [1 - dist[k] for k in shared_keys]
        for label, (sub, fn, expkind) in sub_defs.items():
            y = []
            for k in shared_keys:
                a, b = k
                ap = f"{a}--{b}"
                c = RA.get((st, ap, sub), {})
                val = fn(c)
                if expkind == "nbins":
                    den = exp[a]["nbins"] * exp[b]["nbins"]
                elif expkind == "keep50":
                    den = exp[a]["keep50"] * exp[b]["keep50"]
                elif expkind == "keep25":
                    den = exp[a]["keep25"] * exp[b]["keep25"]
                elif expkind == "keep90":
                    den = exp[a]["keep90"] * exp[b]["keep90"]
                elif expkind == "drop50":
                    den = exp[a]["nbins"] * exp[b]["nbins"] - exp[a]["keep50"] * exp[b]["keep50"]
                y.append(val / den if den > 0 else 0.0)
            res = mantel(x, y, shared_keys)
            if res is None:
                continue
            obs, p, lo, hi = res
            rows.append(dict(stage=st, subset=label, n_arm_pairs=len(shared_keys),
                             n_sim_gt0=int(sum(v > 0 for v in x)),
                             raw_contacts_sum=int(sum(fn(RA.get((st, f"{k[0]}--{k[1]}", sub), {})) for k in shared_keys)),
                             n_nonzero_pairs=int(sum(v > 0 for v in y)),
                             rho=round(obs, 4), p_perm=p, ci_lo=round(lo, 4), ci_hi=round(hi, 4)))
    # sensitivity without the two unmasked X ends (chrX_p, chrX_q)
    shared_masked = [k for k in shared_keys if exp[k[0]]["has_mask"] and exp[k[1]]["has_mask"]]
    for st in STAGES:
        x = [1 - dist[k] for k in shared_masked]
        for label, (sub, fn, expkind) in sub_defs.items():
            y = []
            for k in shared_masked:
                a, b = k; ap = f"{a}--{b}"; c = RA.get((st, ap, sub), {}); val = fn(c)
                if expkind == "nbins": den = exp[a]["nbins"] * exp[b]["nbins"]
                elif expkind == "keep50": den = exp[a]["keep50"] * exp[b]["keep50"]
                elif expkind == "keep25": den = exp[a]["keep25"] * exp[b]["keep25"]
                elif expkind == "keep90": den = exp[a]["keep90"] * exp[b]["keep90"]
                elif expkind == "drop50": den = exp[a]["nbins"] * exp[b]["nbins"] - exp[a]["keep50"] * exp[b]["keep50"]
                y.append(val / den if den > 0 else 0.0)
            res = mantel(x, y, shared_masked)
            if res is None: continue
            obs, p, lo, hi = res
            rows.append(dict(stage=st, subset="masked_arms_" + label, n_arm_pairs=len(shared_masked),
                             n_sim_gt0=int(sum(v > 0 for v in x)),
                             raw_contacts_sum=int(sum(fn(RA.get((st, f"{k[0]}--{k[1]}", sub), {})) for k in shared_masked)),
                             n_nonzero_pairs=int(sum(v > 0 for v in y)),
                             rho=round(obs, 4), p_perm=p, ci_lo=round(lo, 4), ci_hi=round(hi, 4)))
    write_tsv(f"{TAB}/raw_subset_mantel.tsv", rows,
              ["stage", "subset", "n_arm_pairs", "n_sim_gt0", "raw_contacts_sum", "n_nonzero_pairs",
               "rho", "p_perm", "ci_lo", "ci_hi"])

    # ---------- satmask leverage table ----------
    lev = []
    for st in STAGES:
        for label, cdata, dmat in [("nomask", contacts["nomask"][st], dist),
                                   ("sat050_orig", contacts["sat050_orig"][st], dist),
                                   ("sat025_orig", contacts["sat025_orig"][st], dist),
                                   ("sat090_orig", contacts["sat090_orig"][st], dist)]:
            keys = sorted(k for k in cdata if k in dmat and k[0] != k[1])
            if len(keys) < 5: continue
            x = [1 - dmat[k] for k in keys]; y = [cdata[k]["contact"] for k in keys]
            res = mantel(x, y, keys, perms=1000)
            if res is None: continue
            rho_all = res[0]
            for pt in ("all", "pp", "pq", "qq"):
                ks = keys if pt == "all" else [k for k in keys if "".join(sorted((k[0][-1], k[1][-1]))) == pt]
                if len(ks) < 3: continue
                xx = [1 - dmat[k] for k in ks]; yy = [cdata[k]["contact"] for k in ks]
                rr = mantel(xx, yy, ks, perms=1000)
                b = [cdata[k]["bins_mean"] for k in ks]
                # leave-one-arm-out over all arms of the subset
                armset = sorted({a for k in ks for a in k})
                loo = []
                if pt == "all":
                    for a in armset:
                        kk = [k for k in ks if a not in k]
                        r2 = mantel([1 - dmat[k] for k in kk], [cdata[k]["contact"] for k in kk], kk, perms=0) if False else None
                        # fast rank corr without permutations
                        if len(kk) > 5 and len(set(cdata[k]["contact"] for k in kk)) > 1:
                            loo.append(float(np.corrcoef(rankdata([1 - dmat[k] for k in kk]),
                                                         rankdata([cdata[k]["contact"] for k in kk]))[0, 1]))
                def _rho_bins(lim):
                    kk = [k for k in ks if cdata[k]["bins_mean"] >= lim]
                    if len(kk) < 3: return "", 0
                    xx2 = [1 - dmat[k] for k in kk]; yy2 = [cdata[k]["contact"] for k in kk]
                    if len(set(yy2)) < 2 or len(set(xx2)) < 2: return "", len(kk)
                    return round(float(np.corrcoef(rankdata(xx2), rankdata(yy2))[0, 1]), 4), len(kk)
                rb2, nb2 = _rho_bins(2); rb5, nb5 = _rho_bins(5)
                lev.append(dict(stage=st, variant=label, pair_kind=pt,
                                n_arm_pairs=len(ks), n_sim_gt0=int(sum(v > 0 for v in xx)),
                                rho=round(rr[0], 4) if rr else "",
                                p_perm=rr[1] if rr else "",
                                rho_bins_ge2=rb2, n_bins_ge2=nb2, rho_bins_ge5=rb5, n_bins_ge5=nb5,
                                mean_contact=round(float(np.mean(yy)), 6),
                                median_contact=round(float(np.median(yy)), 6),
                                mean_bins=round(float(np.mean(b)), 2),
                                median_bins=round(float(np.median(b)), 2),
                                frac_pairs_bins_le2=round(float(np.mean([v <= 2 for v in b])), 3),
                                frac_pairs_bins_eq1=round(float(np.mean([v <= 1 for v in b])), 3),
                                loo_rho_min=round(min(loo), 4) if loo else "",
                                loo_rho_max=round(max(loo), 4) if loo else ""))
    write_tsv(f"{TAB}/satmask_leverage.tsv", lev,
              ["stage", "variant", "pair_kind", "n_arm_pairs", "n_sim_gt0", "rho", "p_perm",
               "rho_bins_ge2", "n_bins_ge2", "rho_bins_ge5", "n_bins_ge5",
               "mean_contact", "median_contact", "mean_bins", "median_bins",
               "frac_pairs_bins_le2", "frac_pairs_bins_eq1", "loo_rho_min", "loo_rho_max"])

    # ---------- arm-pair orientation table ----------
    all_ap_keys = set()
    for st in STAGES:
        for k in contacts["nomask"][st]: all_ap_keys.add(k)
        for k in contacts["sat050_orig"][st]: all_ap_keys.add(k)
        for (s2, ap, sub) in RA:
            if s2 == st: all_ap_keys.add(tuple(ap.split("--")))
    ap_rows = []
    for st in STAGES:
        for k in sorted(all_ap_keys):
            ap = f"{k[0]}--{k[1]}"
            c = RA.get((st, ap, "all"), {})
            ck = RA.get((st, ap, "bin50keep"), {})
            cc = RA.get((st, ap, "certain"), {})
            cs = RA.get((st, ap, "strict"), {})
            nom = contacts["nomask"][st].get(k)
            sat = contacts["sat050_orig"][st].get(k)
            row = dict(stage=st, arm_a=k[0], arm_b=k[1],
                       pair_kind="".join(sorted((k[0][-1], k[1][-1]))),
                       similarity=round(1 - dist[k], 4) if k in dist else "",
                       in_gate_344=int(k in contacts["nomask"][st]),
                       in_sat050_318=int(k in contacts["sat050_orig"][st]),
                       gate_contact=round(nom["contact"], 6) if nom else "",
                       gate_n_phr_pairs=nom["n_phr_pairs"] if nom else "",
                       gate_bins_total=nom["bins_total"] if nom else "",
                       sat050_contact=round(sat["contact"], 6) if sat else "",
                       sat050_n_phr_pairs=sat["n_phr_pairs"] if sat else "",
                       sat050_bins_total=sat["bins_total"] if sat else "",
                       raw_all=c.get("contacts", 0), raw_both_sat=c.get("both_sat", 0),
                       raw_same_dir=c.get("same_dir", 0), raw_same_strand_sat=c.get("same_sat", 0),
                       raw_near1k=c.get("near1k", 0), raw_near1k_not_both=c.get("near1k_not_both", 0),
                       raw_same_dir_near1k_not_both=c.get("same_dir_near1k_not_both", 0),
                       raw_bin50keep=ck.get("contacts", 0),
                       raw_bin50keep_both_sat=ck.get("both_sat", 0),
                       raw_bin50keep_same_dir=ck.get("same_dir", 0),
                       raw_bin50keep_near1k_not_both=ck.get("near1k_not_both", 0),
                       raw_bin50keep_same_dir_near1k_not_both=ck.get("same_dir_near1k_not_both", 0),
                       raw_certain=cc.get("contacts", 0), raw_strict=cs.get("contacts", 0),
                       exposure_bins_all=(exp[k[0]]["nbins"] * exp[k[1]]["nbins"]) if k[0] in exp and k[1] in exp else "",
                       exposure_bins_keep50=(exp[k[0]]["keep50"] * exp[k[1]]["keep50"]) if k[0] in exp and k[1] in exp else "")
            ap_rows.append(row)
    write_tsv(f"{TAB}/armpair_orientation.tsv", ap_rows,
              ["stage", "arm_a", "arm_b", "pair_kind", "similarity", "in_gate_344", "in_sat050_318",
               "gate_contact", "gate_n_phr_pairs", "gate_bins_total", "sat050_contact", "sat050_n_phr_pairs",
               "sat050_bins_total", "raw_all", "raw_both_sat", "raw_same_dir", "raw_same_strand_sat",
               "raw_near1k", "raw_near1k_not_both", "raw_same_dir_near1k_not_both", "raw_bin50keep",
               "raw_bin50keep_both_sat", "raw_bin50keep_same_dir", "raw_bin50keep_near1k_not_both",
               "raw_bin50keep_same_dir_near1k_not_both", "raw_certain", "raw_strict",
               "exposure_bins_all", "exposure_bins_keep50"])

    # ---------- q-q subset table ----------
    qq_rows = []
    qq_pub_keys = sorted({k for st in STAGES for k in contacts["sat050_orig"][st]
                          if "".join(sorted((k[0][-1], k[1][-1]))) == "qq"})
    for k in qq_pub_keys:
        ap = f"{k[0]}--{k[1]}"
        row = dict(arm_a=k[0], arm_b=k[1], similarity=round(1 - dist[k], 4),
                   gate_contact_lepto=round(contacts["nomask"]["leptotene"][k]["contact"], 6),
                   sat050_contact_lepto=round(contacts["sat050_orig"]["leptotene"][k]["contact"], 6),
                   sat050_bins_total_lepto=contacts["sat050_orig"]["leptotene"][k]["bins_total"],
                   raw_all_lepto=RA.get(("leptotene", ap, "all"), {}).get("contacts", 0),
                   raw_both_sat_lepto=RA.get(("leptotene", ap, "all"), {}).get("both_sat", 0),
                   raw_same_dir_lepto=RA.get(("leptotene", ap, "all"), {}).get("same_dir", 0),
                   raw_bin50keep_lepto=RA.get(("leptotene", ap, "bin50keep"), {}).get("contacts", 0),
                   raw_bin50keep_same_dir_lepto=RA.get(("leptotene", ap, "bin50keep"), {}).get("same_dir", 0),
                   raw_near1k_not_both_lepto=RA.get(("leptotene", ap, "all"), {}).get("near1k_not_both", 0),
                   raw_certain_lepto=RA.get(("leptotene", ap, "certain"), {}).get("contacts", 0))
        # all stages pooled raw and orientation
        for st in STAGES:
            c = RA.get((st, ap, "all"), {}); ck = RA.get((st, ap, "bin50keep"), {})
            row[f"raw_all_{st}"] = c.get("contacts", 0)
            row[f"raw_both_sat_{st}"] = c.get("both_sat", 0)
            row[f"raw_same_dir_{st}"] = c.get("same_dir", 0)
            row[f"raw_bin50keep_{st}"] = ck.get("contacts", 0)
            row[f"raw_bin50keep_same_dir_{st}"] = ck.get("same_dir", 0)
            row[f"raw_near1k_not_both_{st}"] = c.get("near1k_not_both", 0)
            row[f"raw_certain_{st}"] = c.get("contacts", 0) and RA.get((st, ap, "certain"), {}).get("contacts", 0)
        qq_rows.append(row)
    write_tsv(f"{TAB}/qq_subset.tsv", qq_rows,
              ["arm_a", "arm_b", "similarity", "gate_contact_lepto", "sat050_contact_lepto", "sat050_bins_total_lepto",
               "raw_all_lepto", "raw_both_sat_lepto", "raw_same_dir_lepto", "raw_bin50keep_lepto",
               "raw_bin50keep_same_dir_lepto", "raw_near1k_not_both_lepto", "raw_certain_lepto"] +
              [f"{p}_{st}" for p in ("raw_all", "raw_both_sat", "raw_same_dir", "raw_bin50keep",
                                     "raw_bin50keep_same_dir", "raw_near1k_not_both", "raw_certain") for st in STAGES])

    # ---------- stage-level wide reconciliation (deliverable) ----------
    # read back mantel reproduction and haploid table
    mr = {}
    for r in csv.DictReader(open(f"{TAB}/mantel_reproduction.tsv"), delimiter="\t"):
        if r["pairs"] == "all" and r["res_kb"] == "20":
            mr[(r["variant"], r["stage"])] = r
    hm = {}
    for r in csv.DictReader(open(f"{TAB}/haploid_null_mantel.tsv"), delimiter="\t"):
        hm[(r["variant"], r["stage"])] = r
    # same-318 unmasked
    same318 = {}
    for r in csv.DictReader(open(f"{TAB}/mantel_unmasked_on_satpairs.tsv"), delimiter="\t"):
        same318[r["stage"]] = r
    out = []
    for st in STAGES:
        c = RS[st]; n = c["contacts"]
        kk = RK.get((st, "qq", "all"), {})
        row = dict(stage=st)
        def add(name, d, key="rho"):
            row[name] = d.get(key, "") if d else ""
        for v in ("nomask", "sat050_orig", "sat025_orig", "sat090_orig", "seqmask", "both050"):
            r = mr.get((v, st))
            row[f"{v}_n"] = r["n_arm_pairs"] if r else ""
            row[f"{v}_rho"] = r["rho"] if r else ""
            row[f"{v}_p"] = r["p_perm"] if r else ""
        row["same318_unmasked_rho"] = same318[st]["rho_unmasked"]
        row["same318_sat050_rho"] = same318[st]["rho_sat_dropped"]
        for v in ("haploid_contact_nomask", "haploid_contact_sat0.5", "contactfree_far", "contactfree_near",
                  "contactfree_far_sat0.5", "contactfree_near_sat0.5", "contactfree_far_sat0.9", "contactfree_near_sat0.9"):
            r = hm.get((v, st if not v.startswith("contactfree") else ("far" if "_far" in v else "near")))
            row[f"{v}_n"] = r["n_arm_pairs"] if r else ""
            row[f"{v}_rho"] = r["rho"] if r else ""
        row["qq_sat050_n"] = mr.get(("sat050_orig", st), {}).get("n_arm_pairs", "")
        # qq from mantel_reproduction pairs==qq
        row["raw_contacts"] = n
        row["raw_both_sat_pct"] = round(100 * c["both_on_the_satellite"] / n, 2)
        row["raw_opposite_sat_unit_pct"] = round(100 * (1 - c["same_strand_of_the_satellite"] / c["both_on_the_satellite"]), 4)
        row["raw_same_dir_telomere_pct"] = round(100 * c["same_direction_telomere"] / n, 2)
        row["raw_within1kb_notboth"] = c["within_1_kb,_not_both_on_the_satellite"]
        row["raw_same_dir_among_within1kb_notboth_pct"] = round(100 * c["same_direction,_within_1_kb,_not_both_on_the_satellite"] / c["within_1_kb,_not_both_on_the_satellite"], 2)
        row["raw_certain"] = c.get("contacts", 0)  # will override below
        # certain from kind_sub all kinds
        cert = sum(RK.get((st, kd, "certain"), {}).get("contacts", 0) for kd in ("pp", "pq", "qq"))
        row["raw_certain"] = cert
        row["raw_certain_pct"] = round(100 * cert / n, 4)
        b50 = sum(RK.get((st, kd, "bin50keep"), {}).get("contacts", 0) for kd in ("pp", "pq", "qq"))
        b50s = sum(RK.get((st, kd, "bin50keep"), {}).get("same_dir", 0) for kd in ("pp", "pq", "qq"))
        b50nb = sum(RK.get((st, kd, "bin50keep"), {}).get("near1k_not_both", 0) for kd in ("pp", "pq", "qq"))
        b50sd = sum(RK.get((st, kd, "bin50keep"), {}).get("same_dir_near1k_not_both", 0) for kd in ("pp", "pq", "qq"))
        b50bs = sum(RK.get((st, kd, "bin50keep"), {}).get("both_sat", 0) for kd in ("pp", "pq", "qq"))
        b50ss = sum(RK.get((st, kd, "bin50keep"), {}).get("same_sat", 0) for kd in ("pp", "pq", "qq"))
        b50c = sum(RK.get((st, kd, "bin50keep_certain"), {}).get("contacts", 0) for kd in ("pp", "pq", "qq"))
        row["bin50keep_contacts"] = b50
        row["bin50keep_pct_of_all"] = round(100 * b50 / n, 3)
        row["bin50keep_both_sat_pct"] = round(100 * b50bs / b50, 3) if b50 else ""
        row["bin50keep_opposite_sat_unit_pct"] = round(100 * (1 - b50ss / b50bs), 4) if b50bs else ""
        row["bin50keep_same_dir_pct"] = round(100 * b50s / b50, 2) if b50 else ""
        row["bin50keep_within1kb_notboth"] = b50nb
        row["bin50keep_pct_within1kb_notboth"] = round(100 * b50nb / b50, 2) if b50 else ""
        row["bin50keep_same_dir_among_within1kb_notboth_pct"] = round(100 * b50sd / b50nb, 2) if b50nb else ""
        row["bin50keep_certain"] = b50c
        out.append(row)
    # add q-q rho from mantel_reproduction
    for row in out:
        r = None
        for rr in csv.DictReader(open(f"{TAB}/mantel_reproduction.tsv"), delimiter="\t"):
            if rr["variant"] == "sat050_orig" and rr["pairs"] == "qq" and rr["stage"] == row["stage"] and rr["res_kb"] == "20":
                r = rr; break
        if r:
            row["qq_sat050_n"] = r["n_arm_pairs"]; row["qq_sat050_rho"] = r["rho"]; row["qq_sat050_p"] = r["p_perm"]
    cols = ["stage",
            "nomask_n", "nomask_rho", "nomask_p", "sat050_orig_n", "sat050_orig_rho", "sat050_orig_p",
            "same318_unmasked_rho", "same318_sat050_rho", "sat025_orig_n", "sat025_orig_rho", "sat090_orig_n", "sat090_orig_rho",
            "seqmask_n", "seqmask_rho", "both050_n", "both050_rho", "qq_sat050_n", "qq_sat050_rho", "qq_sat050_p",
            "haploid_contact_nomask_n", "haploid_contact_nomask_rho", "haploid_contact_sat0.5_n", "haploid_contact_sat0.5_rho",
            "contactfree_far_n", "contactfree_far_rho", "contactfree_near_n", "contactfree_near_rho",
            "contactfree_far_sat0.5_n", "contactfree_far_sat0.5_rho", "contactfree_near_sat0.5_n", "contactfree_near_sat0.5_rho",
            "contactfree_far_sat0.9_n", "contactfree_far_sat0.9_rho", "contactfree_near_sat0.9_n", "contactfree_near_sat0.9_rho",
            "raw_contacts", "raw_both_sat_pct", "raw_opposite_sat_unit_pct", "raw_same_dir_telomere_pct",
            "raw_within1kb_notboth", "raw_same_dir_among_within1kb_notboth_pct", "raw_certain", "raw_certain_pct",
            "bin50keep_contacts", "bin50keep_pct_of_all", "bin50keep_both_sat_pct", "bin50keep_opposite_sat_unit_pct",
            "bin50keep_same_dir_pct", "bin50keep_within1kb_notboth", "bin50keep_pct_within1kb_notboth",
            "bin50keep_same_dir_among_within1kb_notboth_pct", "bin50keep_certain"]
    write_tsv(f"{TAB}/mouse_stage_reconciliation.tsv", out, cols)
    print("wrote reconciliation tables")

if __name__ == "__main__":
    main()
