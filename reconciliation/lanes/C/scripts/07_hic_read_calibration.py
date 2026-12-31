#!/usr/bin/env python3
"""Hi-C read/contact calibration: real vs contact-free simulated Hi-C.
1. Monomer properties (length, edits, zero-edit share, GC, RepeatMasker and satellite overlap) from contact_reads
   PHR monomer tables (real hg002hic.tsv.gz / chm13.tsv.gz vs sim hg002hicsim31.tsv.gz / chm13sim31.tsv.gz).
2. Contact-level properties (extra_edits, one_end whole-chromosome share, MAPQ, length, edits) from the check tables.
Outputs:
  tables/hic_read_calibration.tsv
  tables/hic_contact_calibration.tsv
  tables/hic_extra_edits_distribution.tsv
"""
import bisect, collections, csv, gzip, os, sys
import numpy as np

SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
OUT = "/home/erikg/phrs/reconciliation/lanes/C/tables"
RM = "/moosefs/guarracino/HPRCv2/PHR_III/hprc_repeatmasker"

def load_merged(bed_paths):
    """Return per-read-contig merged intervals (starts, ends) for repeat and satellite."""
    raw = collections.defaultdict(list); sat = collections.defaultdict(list)
    for path in bed_paths:
        with gzip.open(path, "rt") as f:
            for l in f:
                x = l.rstrip("\n").split("\t")
                if len(x) < 8: continue
                c = x[0]; s = int(x[1]); e = int(x[2]); cls = x[6]
                raw[c].append((s, e))
                if cls == "Satellite": sat[c].append((s, e))
    def merge(d):
        out = {}
        for c, v in d.items():
            v.sort(); ms = []; me = []
            for s, e in v:
                if me and s <= me[-1]:
                    if e > me[-1]: me[-1] = e
                else:
                    ms.append(s); me.append(e)
            out[c] = (ms, me)
        return out
    return merge(raw), merge(sat)

def overlap_frac(intervals, s, e):
    ms, me = intervals
    if not ms: return 0.0
    i = bisect.bisect_right(me, s)  # first end > s
    tot = 0
    while i < len(ms) and ms[i] < e:
        tot += max(0, min(e, me[i]) - max(s, ms[i])); i += 1
    return tot / (e - s) if e > s else 0.0

def prime(genome):
    if genome == "CHM13":
        # CHM13#0#chr1 -> chr1
        raw, sat = load_merged([f"{RM}/chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed.gz"])
        mp = {c: c.split("#")[-1] for c in raw}
    else:
        raw, sat = load_merged([f"{RM}/HG002_hap1.RepeatMasker.bed.gz", f"{RM}/HG002_hap2.RepeatMasker.bed.gz"])
        ren = {}
        for l in open("/moosefs/guarracino/HPRCv2/PHR_III/HiC/HG002/contig_rename.tsv"):
            k, v = l.rstrip("\n").split("\t"); ren[k] = v
        mp = {c: ren[k] for k, c in ((c, c) for c in raw) if c in ren}
    raw2 = {mp.get(c, c): v for c, v in raw.items()}
    sat2 = {mp.get(c, c): v for c, v in sat.items()}
    return raw2, sat2

def monomer_stats(path, raw, sat, label):
    regs = collections.defaultdict(lambda: collections.defaultdict(float))
    vals = collections.defaultdict(list)
    with gzip.open(path, "rt") as f:
        rd = csv.DictReader(f, delimiter="\t")
        for x in rd:
            r = x["region"]; s = int(x["start"]); e = int(x["stop"])
            seq = x["sequence"]; L = int(x["length"]); ed = int(x["edits"]); al = int(x["aligned"]); mq = int(x["mapq"])
            gc = (seq.count("G") + seq.count("C")) / max(len(seq), 1)
            rf = overlap_frac(raw.get(x["chrom"], ([], [])), s, max(e, s))
            sf = overlap_frac(sat.get(x["chrom"], ([], [])), s, max(e, s))
            for key in (r, "all"):
                d = regs[key]; d["n"] += 1; d["len_sum"] += L; d["ed_sum"] += ed; d["al_sum"] += al
                d["zero"] += ed == 0; d["one"] += ed == 1; d["two"] += ed == 2; d["ge3"] += ed >= 3
                d["gc_sum"] += gc; d["rep_sum"] += rf; d["sat_sum"] += sf; d["mq2"] += mq >= 2
                d["len_le150"] += L <= 150; d["ed_gt10"] += ed > 10
            if len(vals[r]) < 0: pass
            # keep lengths/edits in list only for region all/PHR/flank; use subsample cap? store quantiles via numpy for all rows is heavy
    return regs

def contact_stats(path, label, sim=False):
    n = collections.Counter(); exd = collections.Counter(); edmax_list = []
    ex_list = []
    with open(path) as f:
        rd = csv.DictReader(f, delimiter="\t")
        for x in rd:
            n["contacts"] += 1
            ea = int(x["edits_a"]); eb = int(x["edits_b"]); edmax = max(ea, eb)
            ex = x["extra_edits"]
            ex = int(ex) if ex not in ("NA", "") else -1
            if edmax <= 10: n["ed10"] += 1
            if ex >= 3: n["ex3"] += 1
            if edmax <= 10 and ex >= 3: n["ed10_ex3"] += 1
            mq = min(int(x["mapq_a"]), int(x["mapq_b"]))
            if mq >= 2: n["mq2"] += 1; n["mq2_ed10"] += edmax <= 10
            oe = x.get("one_end", "NA")
            whole = oe not in ("NA", "") and (oe.endswith("_p") or oe.endswith("_q")) is False and oe not in (".",)
            # one_end is an end name when it explains, or chromosome name; a whole chromosome means no _p/_q suffix
            if oe not in ("NA", ""):
                oearm = oe.replace("_MATERNAL", "").replace("_PATERNAL", "")
                if not (oearm.endswith("_p") or oearm.endswith("_q")): n["one_end_whole_chrom"] += 1
            exd[min(ex, 41)] += 1
            n["zero_extra"] += ex == 0
            n["sum_abs_edits"] += ea + eb
            n["sum_len"] += int(x["length_a"]) + int(x["length_b"])
    return n, exd

res_rows = []; contact_rows = []; exrows = []
for G in ("CHM13", "HG002"):
    print("loading repeatmasker", G, flush=True)
    raw, sat = prime(G)
    g = G.lower()
    files = [("real", f"{SIM}/realdist/contact_reads/{g}hic.tsv.gz" if G == "HG002" else f"{SIM}/realdist/contact_reads/chm13.tsv.gz"),
             ("sim", f"{SIM}/realdist/contact_reads/{g}hic.tsv.gz" if False else (f"{SIM}/realdist/contact_reads/hg002hicsim31.tsv.gz" if G == "HG002" else f"{SIM}/realdist/contact_reads/chm13sim31.tsv.gz"))]
    for lab, path in files:
        print("monomers", G, lab, path, flush=True)
        regs = monomer_stats(path, raw, sat, lab)
        for r, d in regs.items():
            n = d["n"]
            res_rows.append(dict(genome=G, dataset=lab, region=r, n_monomers=int(n),
                                 mean_length=d["len_sum"] / n, mean_edits=d["ed_sum"] / n,
                                 mean_edits_per_aligned=d["ed_sum"] / max(d["al_sum"], 1),
                                 pct_zero=100 * d["zero"] / n, pct_one=100 * d["one"] / n,
                                 pct_two=100 * d["two"] / n, pct_3plus=100 * d["ge3"] / n,
                                 mean_gc=100 * d["gc_sum"] / n, mean_repeat_frac=100 * d["rep_sum"] / n,
                                 mean_satellite_frac=100 * d["sat_sum"] / n, pct_mapq2=100 * d["mq2"] / n,
                                 pct_len_le150=100 * d["len_le150"] / n, pct_edits_gt10=100 * d["ed_gt10"] / n))
    paths = [("real", f"{SIM}/certain/review/inter/wgh/hg002hic.wgh.tsv" if G == "HG002" else f"{SIM}/certain/review/inter/wgh/chm13.wgh.tsv"),
             ("sim", f"{SIM}/realdist/contact_reads/hg002hicsim31.check.tsv" if G == "HG002" else f"{SIM}/realdist/contact_reads/chm13sim31.check.tsv")]
    for lab, path in paths:
        n, exd = contact_stats(path, lab)
        for k, v in n.items():
            contact_rows.append(dict(genome=G, dataset=lab, metric=k, value=v))
        for ex, c in sorted(exd.items()):
            exrows.append(dict(genome=G, dataset=lab, extra_edits=ex, count=c))

with open(f"{OUT}/hic_read_calibration.tsv", "w") as o:
    H = list(res_rows[0].keys()); o.write("\t".join(H) + "\n")
    for r in res_rows: o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")
with open(f"{OUT}/hic_contact_calibration.tsv", "w") as o:
    o.write("genome\tdataset\tmetric\tvalue\n")
    for r in contact_rows: o.write(f"{r['genome']}\t{r['dataset']}\t{r['metric']}\t{r['value']}\n")
with open(f"{OUT}/hic_extra_edits_distribution.tsv", "w") as o:
    o.write("genome\tdataset\textra_edits\tcount\n")
    for r in exrows: o.write(f"{r['genome']}\t{r['dataset']}\t{r['extra_edits']}\t{r['count']}\n")
print(open(f"{OUT}/hic_read_calibration.tsv").read())
print(open(f"{OUT}/hic_contact_calibration.tsv").read())
