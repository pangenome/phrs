#!/usr/bin/env python3
"""Mouse meiotic Hi-C at 20 kb: per-PHR-pair mean balanced contact over the bin-pairs valid in ALL four stages (common mask),
next to the mean over each stage's own valid bin-pairs (the published hic_contact_norm, reproduced as a check).
usage: common_mask_contact.py --orig SEQ_HIC_SCRIPT --published-dir DIR --mcool-dir DIR --output OUT.tsv"""
import argparse, importlib.util, sys, time
import numpy as np, pandas as pd, cooler
log = lambda m: print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), m, file=sys.stderr, flush=True)
ap = argparse.ArgumentParser()
for k in ("--orig", "--published-dir", "--mcool-dir", "--output"): ap.add_argument(k, required=True)
a = ap.parse_args(); log(f"args {vars(a)}")
spec = importlib.util.spec_from_file_location("shc", a.orig); shc = importlib.util.module_from_spec(spec); spec.loader.exec_module(shc)
ST, RES, HAP = ["leptotene", "zygotene", "pachytene", "diplotene"], 20000, {"1": "_PATERNAL", "2": "_MATERNAL"}
pub = {s: pd.read_csv(f"{a.published_dir}/mouse_{s}_phr_{RES}bp_seqlevel.tsv", sep="\t") for s in ST}
for s in ST: assert (pub[s][["seq_a", "seq_b"]].values == pub[ST[0]][["seq_a", "seq_b"]].values).all(), f"{s}: pair order differs"
P = pub[ST[0]]; log(f"{len(P)} pairs")
reg = lambda x: (lambda r: f"{r[0]}:{r[1]}-{r[2]}" if r else sys.exit(f"FATAL cannot parse {x}"))(shc.seq_to_cooler_region(x, "mouse", HAP))  # same region string as the original
M = {}
for s in ST:
    clr = cooler.Cooler(f"{a.mcool_dir}/zuo2021_{s}.mcool::resolutions/{RES}"); mx = clr.matrix(balance=True); M[s] = []
    for sa, sb in zip(P.seq_a, P.seq_b):
        M[s].append(mx.fetch(reg(sa), reg(sb)))
    log(f"{s}: fetched {len(M[s])} blocks")
rows = []
for i, (sa, sb) in enumerate(zip(P.seq_a, P.seq_b)):
    shp = {M[s][i].shape for s in ST}; assert len(shp) == 1, f"pair {i}: block shapes differ {shp}"
    common = np.all([~np.isnan(M[s][i]) for s in ST], axis=0); r = dict(seq_a=sa, seq_b=sb, bin_pairs=int(common.size), common_valid=int(common.sum()))
    for s in ST:
        own = ~np.isnan(M[s][i]); r[f"{s}_own_valid"] = int(own.sum()); r[f"{s}_own_mean"] = float(np.nansum(M[s][i]) / own.sum()) if own.any() else np.nan
        r[f"{s}_common_mean"] = float(M[s][i][common].mean()) if common.any() else np.nan
    rows.append(r)
O = pd.DataFrame(rows)
for s in ST:
    d = np.abs(O[f"{s}_own_mean"].values - pub[s].hic_contact_norm.values); bins_eq = (O[f"{s}_own_valid"].values == pub[s].hic_bins.values).all()
    log(f"{s}: own-mask mean vs published hic_contact_norm, max abs diff {np.nanmax(d):.3g} (published max {pub[s].hic_contact_norm.max():.3g}), valid bin-pairs equal: {bins_eq}")
    if not bins_eq or np.nanmax(d) > 1e-9 * pub[s].hic_contact_norm.max(): sys.exit(f"FATAL {s}: does not reproduce the published table")
log(f"pairs with at least one common valid bin-pair: {(O.common_valid > 0).sum()} of {len(O)}; dropped {(O.common_valid == 0).sum()} with none")
O.to_csv(a.output, sep="\t", index=False); log("end")
