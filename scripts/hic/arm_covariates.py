#!/usr/bin/env python3
"""Per-arm covariates for the partial Mantel test (contact_controls_r3m3.py --arm-cov): A/B compartment and Alu/L1
content of each chromosome end, for the question whether repeat-driven compartments (homotypic Alu/L1 clustering)
explain the similarity-contact correlation.

compartment  mean first eigenvector (hicPCA bedgraph, 100 kb) over the bins overlapping the extended end domain
             (ext_start..ext_end of the null-simulation domains: PHR window, 100 kb flank and 500 kb inward). The sign
             of each chromosome's eigenvector is set so that it correlates positively with the GC fraction of its
             bins (A compartment = positive), as cooltools phases by GC.
alu, l1      fraction of the PHR window (phr_start..phr_end) covered by RepeatMasker rows of family Alu, or L1
             (column 8), overlaps merged.
Ends are named chrN_HAP_p (HG002) or chrN_p (CHM13); the output has one row per arm (chrN_p), the mean over the
haplotypes of that arm, as contact_controls_r3m3.py collapses haplotype-resolved matrices.
--rep-calls CALLS --rep-samples S1 S2 ... --rep-dir DIR replaces alu and l1 by the fraction of the whole 500 kb terminal window
of the arm (window names of the PHR calls table) in other individuals, median over all their windows of the arm, from DIR/SAMPLE_hap{1,2}.RepeatMasker.bed.gz.
Used for HG002 because its RepeatMasker file is not usable for L1: the L1 rows are 6 kb hits that overlap each other (17 rows,
113,496 bp in a 70,000 bp window) and the per-arm L1 fraction disagrees with CHM13 (Spearman 0.224, Alu 0.904).
usage: arm_covariates.py DOMAINS_TSV E1_BEDGRAPH FASTA RMSK_BED_GZ OUT_TSV [--rename CONTIG_RENAME_TSV] [--strip PREFIX] [--rep-calls CALLS --rep-samples S ... --rep-dir DIR]
"""
import argparse, collections, gzip, re, sys
import numpy as np, pysam
from scipy.stats import spearmanr

ap = argparse.ArgumentParser(); [ap.add_argument(k) for k in ("domains", "e1", "fasta", "rmsk", "out")]
ap.add_argument("--rename", help="RepeatMasker contig -> matrix chromosome (2 columns)")
ap.add_argument("--strip", help="prefix to remove from RepeatMasker contig names (e.g. CHM13#0#)")
ap.add_argument("--rep-calls"); ap.add_argument("--rep-samples", nargs="+"); ap.add_argument("--rep-dir")
a = ap.parse_args()
log = lambda *m: print(*m, file=sys.stderr, flush=True)
h =open(a.domains).readline().rstrip("\n").split("\t"); dom = [dict(zip(h, l.rstrip("\n").split("\t"))) for l in list(open(a.domains))[1:]]
log(f"{a.domains}: {len(dom)} ends")
E = collections.defaultdict(list)
for l in open(a.e1):
    if l.startswith(("track", "#")): continue
    c, s, e, v = l.split()[:4]; E[c].append((int(s), int(e), float(v)))
fa = pysam.FastaFile(a.fasta); flip = {}; need = {d["chrom"] for d in dom}
log(f"phasing the {len(need)} chromosomes with ends; not phased (no end): {sorted(set(E) - need)}")
for c, rows in E.items():
    if c not in need: continue
    gc, ev = [], []
    for s, e, v in rows:
        if not np.isfinite(v) or v == 0: continue  # masked bins are 0 or nan in hicPCA output
        q = fa.fetch(c, s, e).upper(); acgt = sum(q.count(b) for b in "ACGT")
        if acgt < 0.5 * (e - s): continue
        gc.append((q.count("G") + q.count("C")) / acgt); ev.append(v)
    r = spearmanr(gc, ev)[0] if len(ev) > 10 else np.nan
    if not np.isfinite(r): raise SystemExit(f"FATAL: cannot phase {c} ({len(ev)} usable bins)")
    flip[c] = -1.0 if r < 0 else 1.0
    log(f"{c}: {len(rows)} bins, {len(ev)} with eigenvector and sequence, rho(E1, GC) {r:.3f}, sign {flip[c]:+.0f}")
ren = dict(l.split()[:2] for l in open(a.rename)) if a.rename else {}
R = collections.defaultdict(list); kept = dropped = 0
with gzip.open(a.rmsk, "rt") as f:
    for l in f:
        x = l.split("\t"); c = ren.get(x[0], x[0])
        if a.strip and c.startswith(a.strip): c = c[len(a.strip):]
        if c not in need or x[7] not in ("Alu", "L1"): dropped += 1; continue
        R[(c, x[7])].append((int(x[1]), int(x[2]))); kept += 1
log(f"{a.rmsk}: {kept} Alu/L1 rows on the end chromosomes kept, {dropped} other rows dropped")
def cover(iv, s, e):
    iv = sorted((max(p, s), min(q, e)) for p, q in iv if q > s and p < e); tot = 0; cs = ce = None
    for p, q in iv:
        if cs is None or p > ce: tot += 0 if cs is None else ce - cs; cs, ce = p, q
        else: ce = max(ce, q)
    return tot + (0 if cs is None else ce - cs)
arm = collections.defaultdict(list)
for d in dom:
    c = d["chrom"]; s, e = int(d["ext_start"]), int(d["ext_end"]); ps, pe = int(d["phr_start"]), int(d["phr_end"])
    if c not in E: raise SystemExit(f"FATAL: no eigenvector for {c}")
    v = [x for p, q, x in E[c] if q > s and p < e and np.isfinite(x) and x != 0]
    if not v: raise SystemExit(f"FATAL: no eigenvector bin over {d['end']} {c}:{s}-{e}")
    comp = flip[c] * float(np.mean(v)); alu = cover(R[(c, "Alu")], ps, pe) / (pe - ps); l1 = cover(R[(c, "L1")], ps, pe) / (pe - ps)
    name = re.sub(r"_(MATERNAL|PATERNAL)_", "_", d["end"]); arm[name].append((comp, alu, l1))
    log(f"{d['end']}: compartment {comp:.4f} ({len(v)} bins), Alu {alu:.4f}, L1 {l1:.4f} (PHR {pe - ps} bp)")
if a.rep_calls:  # alu and l1 from the 500 kb terminal windows of other individuals: median over all their windows of the arm
    import statistics
    W = collections.defaultdict(list)  # sample -> [(haplotype contig, start0, end, arm)]
    for l in list(open(a.rep_calls))[1:]:
        q = l.split("\t")[0]; smp = q.split("#")[0]
        if smp not in a.rep_samples: continue
        m = re.match(r"(.+):(\d+)-(\d+)_(chr[0-9XY]+)_([pq])arm$", q); W[(smp, q.split("#")[1])].append((m.group(1), int(m.group(2)) - 1, int(m.group(3)), f"{m.group(4)}_{m.group(5)}"))
    vals = collections.defaultdict(list)
    for (smp, hp), ws in sorted(W.items()):
        need_c = {w[0] for w in ws}; RR = collections.defaultdict(list)
        with gzip.open(f"{a.rep_dir}/{smp}_hap{hp}.RepeatMasker.bed.gz", "rt") as f:
            for l in f:
                x = l.split("\t")
                if x[0] in need_c and x[7] in ("Alu", "L1"): RR[(x[0], x[7])].append((int(x[1]), int(x[2])))
        fr = [(w[3],) + tuple(cover(RR[(w[0], t)], w[1], w[2]) / (w[2] - w[1]) for t in ("Alu", "L1")) for w in ws]
        for k, al, l1 in fr: vals[k].append((al, l1))
        log(f"{smp} hap{hp}: {len(ws)} windows, median Alu {statistics.median(x[1] for x in fr):.3f}, median L1 {statistics.median(x[2] for x in fr):.3f}")
    miss = sorted(set(arm) - set(vals))
    if miss: raise SystemExit(f"FATAL: no window in {sorted(set(k[0] for k in W))} for arms {miss}")
    for k in arm:
        al, l1 = (statistics.median(v[i] for v in vals[k]) for i in (0, 1)); arm[k] = [(np.mean([v[0] for v in arm[k]]), al, l1)]
        log(f"{k}: {len(vals[k])} windows, median Alu {al:.4f}, median L1 {l1:.4f}")
with open(a.out, "w") as o:
    o.write("arm\tcompartment\talu\tl1\n")
    for k, v in sorted(arm.items()): o.write(k + "\t" + "\t".join(f"{x:.6f}" for x in np.mean(v, axis=0)) + "\n")
log(f"wrote {len(arm)} arms to {a.out}")
