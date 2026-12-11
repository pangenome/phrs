#!/usr/bin/env python3
"""PHR-pair Hi-C contact table for the mouse meiosis Mantel test, identical to
/moosefs/guarracino/HPRCv2/scripts/community/sequence_hic_correlation.py (whose functions are imported and reused), with one
addition: bins whose satellite fraction is >= --min-sat-frac (satellite intervals from --mask-bed, cooler chromosome
coordinates) are set to NaN before the balanced contacts of a pair are summed, exactly as ICE-masked bins already are.
With an empty --mask-bed the output equals the original table (checked by the caller).
Extra columns: bins_a_sat, bins_b_sat (satellite bins removed from each region).
usage: seqlevel_masked.py --orig ORIG_SCRIPT --similarity SIM --fai PHR_FAI --matrix MCOOL --resolution RES
                          --mask-bed BED --min-sat-frac 0.5 --output OUT.tsv"""
import argparse, collections, importlib.util, sys, time
import numpy as np, pandas as pd, cooler
log = lambda m: print(time.strftime("%Y-%m-%d %H:%M:%S"), m, file=sys.stderr, flush=True)
ap = argparse.ArgumentParser()
for k in ("--orig", "--similarity", "--fai", "--matrix", "--mask-bed", "--output"): ap.add_argument(k, required=True)
ap.add_argument("--resolution", type=int, required=True); ap.add_argument("--min-sat-frac", type=float, default=0.5)
ap.add_argument("--min-region-bp", type=int, default=5000)
a = ap.parse_args()
log(f"args {vars(a)}")
spec = importlib.util.spec_from_file_location("shc", a.orig); shc = importlib.util.module_from_spec(spec); spec.loader.exec_module(shc)
hap_map = {"1": "_PATERNAL", "2": "_MATERNAL"}  # --hap-map 1:PATERNAL,2:MATERNAL as in the original runs
seqs = {}
for l in open(a.fai):
    c = l.rstrip("\n").split("\t")
    if int(c[1]) < a.min_region_bp: continue
    r = shc.seq_to_cooler_region(c[0], "mouse", hap_map)
    if r is None: raise SystemExit(f"FATAL cannot parse {c[0]}")
    seqs[c[0]] = r
clr = cooler.Cooler(f"{a.matrix}::resolutions/{a.resolution}" if a.matrix.endswith(".mcool") else a.matrix)
valid = {}
for s, (cc, st, en, bc, arm) in seqs.items():
    if cc not in clr.chromnames: raise SystemExit(f"FATAL cooler has no {cc}")
    st, en = max(0, st), min(en, clr.chromsizes[cc])
    if en - st >= a.min_region_bp: valid[s] = (cc, st, en, bc, arm)
log(f"{len(seqs)} PHR sequences, {len(valid)} with valid cooler coordinates, resolution {clr.binsize}")
iv = collections.defaultdict(list)
for l in open(a.mask_bed):
    c = l.split(); iv[c[0]].append((int(c[1]), int(c[2])))
bins = clr.bins()[:][["chrom", "start", "end"]]
satbin = {}
for cc, g in bins.groupby("chrom", observed=True):
    if cc not in iv: continue
    cov = np.zeros(len(g)); st = g["start"].to_numpy(); en = g["end"].to_numpy()
    for s, e in iv[cc]:
        i0, i1 = np.searchsorted(en, s, side="right"), np.searchsorted(st, e, side="left")
        for i in range(i0, i1): cov[i] += min(e, en[i]) - max(s, st[i])
    satbin[cc] = (g.index.to_numpy(), cov / (en - st) >= a.min_sat_frac)
log(f"satellite bins at >= {a.min_sat_frac}: {sum(int(m.sum()) for _, m in satbin.values())} over {len(satbin)} chromosomes")
def satmask(cc, st, en):
    i0, i1 = clr.extent(f"{cc}:{st}-{en}")
    if cc not in satbin: return np.zeros(i1 - i0, bool)
    idx, m = satbin[cc]; return m[i0 - idx[0]:i1 - idx[0]]
sim = shc.load_similarity_matrix(a.similarity, seq_set=set(valid))
names = sorted(valid); rows = []; n_inter = n_skip = 0
for i, sa in enumerate(names):
    ca, s1, e1, ba, aa = valid[sa]; ma = satmask(ca, s1, e1)
    for sb in names[i + 1:]:
        cb, s2, e2, bb, ab = valid[sb]
        if ba == bb: continue
        n_inter += 1
        mat = clr.matrix(balance=True).fetch(f"{ca}:{s1}-{e1}", f"{cb}:{s2}-{e2}")
        mb = satmask(cb, s2, e2)
        if mat.shape != (len(ma), len(mb)): raise SystemExit(f"FATAL shape {mat.shape} vs masks {len(ma)},{len(mb)} for {sa} {sb}")
        mat = mat.copy(); mat[ma, :] = np.nan; mat[:, mb] = np.nan
        ok = ~np.isnan(mat)
        if not ok.any(): n_skip += 1; continue
        tot, nb = float(np.nansum(mat)), int(ok.sum())
        rows.append(dict(seq_a=sa, seq_b=sb, chr_a=ba, arm_a=f"{ba}_{aa}", chr_b=bb, arm_b=f"{bb}_{ab}", size_a=e1 - s1, size_b=e2 - s2,
                         jaccard=sim.get((sa, sb), 0.0), hic_contact_raw=tot, hic_contact_norm=tot / nb, hic_bins=nb,
                         bins_a_sat=int(ma.sum()), bins_b_sat=int(mb.sum())))
pd.DataFrame(rows).to_csv(a.output, sep="\t", index=False)
log(f"{n_inter} inter-chromosomal pairs, {n_skip} without any valid bin dropped, {len(rows)} written to {a.output}")
