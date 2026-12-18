#!/usr/bin/env python3
"""Numbers of the TERRA Results subsection and Methods, on the submitted (march, 18,827 windows) and final (18,794) sets.

1. Annotated genes at the tip: for each of the 46 CHM13 window ends, the distance between the telomere-proximal end
   of the window and each RefSeq Liftoff v5.2 gene transcription start site (TSS; + strand: GFF start, - strand: GFF
   end; p arm: TSS - window start, q arm: window end - TSS, 1-based window coordinates from the window name).
   A "tip-gene arm" is an arm whose CHM13 end has at least one annotated TSS within 0-5,000 bp of that end.
   The CHM13 windows are the same 46 in both sets, so this part does not depend on the set.
2. Tip-gene arms against the other arms: per-arm paralogous/allelic ratio = median, over the 2 kb to 300 kb distance
   bins from 6 kb on (the excluded TERRA zone is 0-6 kb), of the per-arm bin ratios in telomere_end_ratio_curves.py
   output ('arms'); chrY arms are left out because CHM13 has no Y; two-sided Mann-Whitney U test.
3. Composition (from terra_tip_composition.py): per interval, median and mean over windows of each measure, over all
   windows of the set and over a seeded random sample of 30 windows (CpG, GC, low complexity) and 40 windows
   (telomeric units), as the Methods state; CpG-island prevalence at 0-2 kb by tip-gene status of the window's arm.
usage: terra_tip_summary.py GFF3.gz FINAL.fai COMPOSITION.tsv MARCH_CURVES.json FINAL_CURVES.json OUTPREFIX [SEED]
"""
import gzip, json, random, re, statistics as st, sys, time
from collections import defaultdict
from scipy.stats import mannwhitneyu


def log(msg):
    print(f"[{time.strftime('%F %T %Z')}] {msg}", file=sys.stderr, flush=True)


gff, fai, comp, mcurves, fcurves, out = sys.argv[1:7]
seed = int(sys.argv[7]) if len(sys.argv) > 7 else 20261217
log(f"start: gff {gff}, final fai {fai}, composition {comp}, curves {mcurves} {fcurves}, out {out}, seed {seed}")
final = set(l.split("\t")[0] for l in open(fai))
win = {}
for n in final:
    m = re.match(r"CHM13#0#(chr\w+):(\d+)-(\d+)_(chr\w+)_(p|q)arm$", n)
    if m:
        win[f"{m.group(4)}_{m.group(5)}"] = (m.group(1), int(m.group(2)), int(m.group(3)))
log(f"{len(final)} final windows, {len(win)} CHM13 ends")
genes = defaultdict(list)
for l in gzip.open(gff, "rt"):
    f = l.rstrip("\n").split("\t")
    if l[0] == "#" or len(f) < 9 or f[2] != "gene":
        continue
    a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
    genes[f[0]].append((int(f[3]) if f[6] == "+" else int(f[4]), a.get("gene_name", a.get("ID")), a.get("gene_biotype", "NA")))
tss_rows, tip = [], set()
for arm, (c, s, e) in sorted(win.items()):
    for t, name, bt in genes[c]:
        d = t - s if arm.endswith("_p") else e - t
        if 0 <= d <= 5000:
            tss_rows.append((arm, name, bt, d)); tip.add(arm)
with open(out + ".tip_tss.tsv", "w") as fo:
    fo.write("arm\tgene\tbiotype\ttss_distance_bp\n")
    for r in sorted(tss_rows, key=lambda r: r[3]):
        fo.write("\t".join(map(str, r)) + "\n")
w2 = {r[0] for r in tss_rows if r[3] <= 2000}
ddx = [r for r in tss_rows if r[1].startswith("DDX11L")]
log(f"TSS within 2 kb: {len(w2)} of {len(win)} ends; within 5 kb: {len(tip)} ends, {len(tss_rows)} genes, "
    f"DDX11L {len(ddx)} at {min(r[3] for r in ddx)}-{max(r[3] for r in ddx)} bp; within 1 kb: "
    f"{[(r[1], r[3]) for r in tss_rows if r[3] <= 1000]}")
res = [f"tss_within_2kb_ends\t{len(w2)}\ttss_within_5kb_ends\t{len(tip)}\tgenes_within_5kb\t{len(tss_rows)}\t"
       f"ddx11l\t{len(ddx)}\ttip_arms\t{','.join(sorted(tip))}"]
for tag, path in (("march", mcurves), ("final", fcurves)):
    c = json.load(open(path))
    r = {}
    for a, bins in c["arms"].items():
        v = [b["ratio"] for b in bins if b["from_kb"] >= 6 and b.get("ratio") is not None]
        if v and not a.startswith("chrY"):
            r[a] = st.median(v)
    x = [v for a, v in r.items() if a in tip]; y = [v for a, v in r.items() if a not in tip]
    p = mannwhitneyu(x, y, alternative="two-sided").pvalue
    no_ratio = sorted(a for a in c["arms"] if a not in r and not a.startswith("chrY"))
    log(f"{tag}: tip arms {len(x)} median {st.median(x):.2f}, other arms {len(y)} median {st.median(y):.2f}, "
        f"Mann-Whitney p {p:.3f}; arms without a ratio from 6 kb on: {no_ratio}")
    res.append(f"tipgene_mwu\t{tag}\tn_tip\t{len(x)}\tmedian_tip\t{st.median(x):.2f}\tn_other\t{len(y)}\t"
               f"median_other\t{st.median(y):.2f}\tp\t{p:.3f}\tno_ratio\t{','.join(no_ratio)}")
rows = defaultdict(dict)
with open(comp) as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    for l in fh:
        f = dict(zip(hdr, l.rstrip("\n").split("\t")))
        rows[f["window"]][f["interval_kb"]] = f
log(f"composition: {len(rows)} windows")
measures = ["gc", "cpg_oe", "telo_units_per_kb", "lowcomplex_frac", "lowcomplex_dup_frac", "n_frac"]
for tag, names in (("march", sorted(rows)), ("final", sorted(n for n in rows if n in final))):
    rng = random.Random(seed)
    samples = {"all": names, "sample30": rng.sample(names, 30), "sample40": random.Random(seed).sample(names, 40)}
    for sname, ns in samples.items():
        for iv in rows[names[0]]:
            for m in measures:
                v = [float(rows[n][iv][m]) for n in ns if rows[n][iv][m] != "nan"]
                res.append(f"composition\t{tag}\t{sname}\t{len(ns)}\t{iv}\t{m}\tn_values\t{len(v)}\t"
                           f"median\t{st.median(v):.4f}\tmean\t{st.mean(v):.4f}")
        for status in ("tip", "no_tip"):
            ws = [n for n in ns if (rows[n]["0-2"]["arm"] in tip) == (status == "tip") and not rows[n]["0-2"]["arm"].startswith("chrY")]
            isl = sum(int(rows[n]["0-2"]["island"]) for n in ws)
            res.append(f"island_0-2kb\t{tag}\t{sname}\t{status}\twindows\t{len(ws)}\tisland\t{isl}\t"
                       f"pct\t{100 * isl / len(ws) if ws else float('nan'):.1f}")
    log(f"{tag}: {len(names)} windows summarized")
open(out + ".summary.tsv", "w").write("\n".join(res) + "\n")
log(f"done: {out}.summary.tsv, {out}.tip_tss.tsv")
