#!/usr/bin/env python3
"""Why does balancing mask (weight NaN) the 20 kb bins of mouse PHRs?  For each stage: one pass over all pixels gives every bin's
marginal and number of non-zero pixels without the first ignore_diags diagonals; cooler's filters are re-applied (min_nnz, min_count,
mad_max on log marginals, as stored in the weight attributes) and compared with the NaN weights; then every bin overlapping a PHR is
written with its marginal, filter that removes it, satellite fraction, haplotype and distance from the telomere.
usage: masked_bins.py --orig SEQ_HIC_SCRIPT --published-dir DIR --mcool-dir DIR --sat-bed BED --out-prefix PREFIX"""
import argparse, importlib.util, sys, time, collections
import numpy as np, pandas as pd, cooler, h5py
log = lambda m: print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), m, file=sys.stderr, flush=True)
ap = argparse.ArgumentParser()
for k in ("--orig", "--published-dir", "--mcool-dir", "--sat-bed", "--out-prefix"): ap.add_argument(k, required=True)
a = ap.parse_args(); log(f"args {vars(a)}")
spec = importlib.util.spec_from_file_location("shc", a.orig); shc = importlib.util.module_from_spec(spec); spec.loader.exec_module(shc)
ST, RES, HAP = ["leptotene", "zygotene", "pachytene", "diplotene"], 20000, {"1": "_PATERNAL", "2": "_MATERNAL"}
pub = pd.read_csv(f"{a.published_dir}/mouse_leptotene_phr_{RES}bp_seqlevel.tsv", sep="\t"); seqs = sorted(set(pub.seq_a) | set(pub.seq_b)); log(f"{len(seqs)} PHRs")
sat = collections.defaultdict(list)
for l in open(a.sat_bed): c, s, e = l.split()[:3]; sat[c].append((int(s), int(e)))
rows, summ = [], []
for st in ST:
    uri = f"{a.mcool_dir}/zuo2021_{st}.mcool::resolutions/{RES}"; clr = cooler.Cooler(uri); n = clr.info["nbins"]
    with h5py.File(f"{a.mcool_dir}/zuo2021_{st}.mcool") as f: at = dict(f[f"resolutions/{RES}/bins/weight"].attrs)
    w = clr.bins()["weight"][:].values; ig = int(at["ignore_diags"]); log(f"{st}: {n} bins, nnz {clr.info['nnz']}, balance attrs {at}")
    marg = np.zeros(n); nnz = np.zeros(n, np.int64); px = clr.pixels(); step = 50_000_000
    for i0 in range(0, clr.info["nnz"], step):
        p = px[i0:i0 + step]; b1, b2, cnt = p.bin1_id.values, p.bin2_id.values, p["count"].values.astype(float); k = np.abs(b2 - b1) >= ig
        b1, b2, cnt = b1[k], b2[k], cnt[k]; off = b1 != b2
        marg += np.bincount(b1, cnt, n) + np.bincount(b2[off], cnt[off], n); nnz += np.bincount(b1, minlength=n) + np.bincount(b2[off], minlength=n)
        log(f"{st}: pixels {min(i0 + step, clr.info['nnz'])}/{clr.info['nnz']}")
    why = np.full(n, "", object); why[nnz < at["min_nnz"]] = "min_nnz"; why[(why == "") & (marg <= at["min_count"])] = "min_count"
    nm = marg.copy(); offs = clr._load_dset("indexes/chrom_offset")  # cooler 0.10 _balance.py: marginals divided by their chromosome's median non-zero marginal,
    for lo, hi in zip(offs[:-1], offs[1:]):                               # then bins below exp(median - mad_max * MAD) of the non-zero log values are dropped (MAD unscaled)
        cm = marg[lo:hi]; nm[lo:hi] = cm / np.median(cm[cm > 0]) if (cm > 0).any() else np.nan
    lm = np.log(nm[nm > 0]); med = np.median(lm); mad = np.median(np.abs(lm - med)); cut = np.exp(med - at["mad_max"] * mad)
    why[(why == "") & (nm < cut)] = "mad_max"; why[(why == "") & np.isnan(w)] = "other"; med = np.log(np.median(marg[marg > 0]))
    agree = ((why != "") == np.isnan(w)); log(f"{st}: re-applied filters vs NaN weights: agree {agree.mean():.6f} ({(~agree).sum()} bins differ); masked {np.isnan(w).sum()}, by min_nnz {(why=='min_nnz').sum()}, min_count {(why=='min_count').sum()}, mad_max {(why=='mad_max').sum()}, other {(why=='other').sum()}, mad cutoff {cut:.4g} of the chromosome median")
    summ.append(dict(stage=st, bins=n, masked=int(np.isnan(w).sum()), agree=int(agree.sum()), min_nnz=int((why=='min_nnz').sum()), min_count=int((why=='min_count').sum()), mad_max=int((why=='mad_max').sum()), other=int((why=='other').sum()), mad_cutoff=float(cut), median_marginal=float(np.exp(med)), converged=bool(at["converged"]), var=float(at["var"])))
    for s in seqs:
        cc, s0, e0, bc, arm = shc.seq_to_cooler_region(s, "mouse", HAP); ext = clr.extent(f"{cc}:{s0}-{e0}"); off0 = clr.offset(cc)
        for b in range(*ext):
            bs = (b - off0) * RES; be = bs + RES; sf = sum(max(0, min(be, y) - max(bs, x)) for x, y in sat[cc]) / RES
            rows.append(dict(stage=st, phr=s, hap=cc.split("_")[-1], arm=arm, chrom=cc, bin_start=bs, masked=bool(np.isnan(w[b])), why=why[b], marginal=marg[b], nnz=int(nnz[b]), rel_marginal=marg[b] / np.exp(med), chrom_rel_marginal=nm[b], sat_frac=sf))
    log(f"{st}: {sum(r['stage'] == st for r in rows)} PHR bins written")
pd.DataFrame(rows).to_csv(a.out_prefix + ".bins.tsv", sep="\t", index=False); pd.DataFrame(summ).to_csv(a.out_prefix + ".summary.tsv", sep="\t", index=False); log("end")
