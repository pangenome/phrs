#!/usr/bin/env python3
"""Coverage and confidence of HPRC r2 PCLAI local-ancestry calls over the telomere-anchored 500 kb flanks.

For every flank of the calls table (one row per flank, name SAMPLE#HAP#CONTIG:START-END_chrN_Xarm, 1-based inclusive),
reads the PCLAI asm_coord BED of that haplotype and reports the fraction of the flank covered by calls and the lowest
call confidence (BED score) overlapping it. For every haplotype it also reads the chm13_coord BED and reports the fraction
of each CHM13 flank (the CHM13 rows of the same table) covered by calls projected onto CHM13.

Usage: pclai_flank_coverage.py --calls w500final33.f773342.calls.tsv --listing pclai_s3_listing.txt --release pclai_v1.1 --out PREFIX [--threads 16]
--listing is the output of `aws s3 ls --no-sign-request --recursive s3://human-pangenomics/submissions/07F483C1-0454-48C0-9330-6E3814757C52--release2_pclai_beds/`.
--release is `pclai` (v1.0) or `pclai_v1.1`. Writes PREFIX.flanks.tsv, PREFIX.chm13.tsv and prints the summary.
"""
import argparse, re, statistics, sys, time, urllib.error, urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

URL = "https://s3-us-west-2.amazonaws.com/human-pangenomics/"
def log(m): print(f"[{time.strftime('%Y-%m-%d %H:%M:%S %Z')}] {m}", file=sys.stderr, flush=True)

def covered(ivs, s, e):
    """bp of [s,e) covered by the union of intervals ivs (list of (start,end,score)); lowest score overlapping."""
    cur, tot, low = s, 0, None
    for a, b, sc in sorted(ivs):
        if b <= s or a >= e: continue
        low = sc if low is None else min(low, sc)
        a, b = max(a, cur), min(b, e)
        if b > a: tot += b - a; cur = b
    return tot, low

def fetch(key, contigs, coord):
    for attempt in (1, 2, 3):  # S3 resets a connection now and then: retry twice, logged, then fail
        try:
            with urllib.request.urlopen(URL + key, timeout=300) as r: lines = r.read().decode().splitlines()
            break
        except (urllib.error.URLError, ConnectionError, TimeoutError) as e:
            log(f"download {key} attempt {attempt} failed: {e}")
            if attempt == 3: raise
            time.sleep(10 * attempt)
    out, haps = defaultdict(list), set()
    for l in lines:
        f = l.split("\t"); haps.add(f[3].split("/")[1])
        if f[0] in contigs: out[f[0]].append((int(f[1]), int(f[2]), int(f[4])))
    if len(haps) != 1: sys.exit(f"ERROR {key}: haplotype labels {haps}")
    return key, coord, haps.pop().lstrip("h"), len(lines), out

ap = argparse.ArgumentParser(); ap.add_argument("--calls", required=True); ap.add_argument("--listing", required=True)
ap.add_argument("--release", required=True, choices=["pclai", "pclai_v1.1"]); ap.add_argument("--out", required=True); ap.add_argument("--threads", type=int, default=16)
a = ap.parse_args()
log(f"inputs calls={a.calls} listing={a.listing} release={a.release} out={a.out} threads={a.threads}")

pat = re.compile(r"^(.+?)#(\d+)#(.+):(\d+)-(\d+)_(chr\w+?)_([pq])arm$")
flanks, chm13 = [], []
for i, l in enumerate(open(a.calls)):
    if i == 0: continue
    f = l.rstrip("\n").split("\t"); m = pat.match(f[0])
    if not m: sys.exit(f"ERROR: unparsed flank name {f[0]}")
    s, h, c, b, e, ch, arm = m.groups()
    rec = dict(name=f[0], sample=s, hap=h, contig=f"{s}#{h}#{c}", start=int(b) - 1, end=int(e), arm=f"{ch}{arm}", phr=f[3] != ".")
    (chm13 if s == "CHM13" else flanks).append(rec)
log(f"flanks read: {len(flanks) + len(chm13)} ({len(chm13)} CHM13, {sum(r['phr'] for r in flanks + chm13)} with a PHR)")

keys = defaultdict(list)  # sample -> [(key, coord)]; file names are SAMPLE_hapN_, SAMPLE_mat_/_pat_ or hg002v1.1.pat/.mat_MT
for l in open(a.listing):
    k = l.split()[-1]; m = re.search(r"release2_pclai_beds/([^/]+)/local_ancestry/bed/[^/]+\.(pclai(?:_v1\.1)?)\.(asm|chm13)_coord\.bed$", k)
    if m and m.group(2) == a.release and m.group(1) != "CHM13": keys[m.group(1)].append((k, m.group(3)))
log(f"BED keys for {a.release}: {sum(map(len, keys.values()))} in {len(keys)} samples (asm {sum(c == 'asm' for v in keys.values() for _, c in v)}, chm13 {sum(c == 'chm13' for v in keys.values() for _, c in v)})")
haps = sorted({(r["sample"], r["hap"]) for r in flanks})
samples = sorted({s for s, h in haps})
log(f"haplotypes with flanks: {len(haps)} in {len(samples)} samples; samples without BEDs: {[s for s in samples if s not in keys]}")
fcontigs = {r["contig"] for r in flanks}
chm13_names = {r["contig"].split("#")[2] for r in chm13}
jobs = [(k, fcontigs if c == "asm" else chm13_names, c) for s in samples for k, c in keys.get(s, [])]
log(f"BEDs to read: {len(jobs)}")
asm, c13, src = {}, {}, {}
with ThreadPoolExecutor(a.threads) as ex:
    for n, (k, coord, h, nl, d) in enumerate(ex.map(lambda j: fetch(*j), jobs), 1):
        s = k.split("/")[-4]
        if coord == "chm13":
            if (s, h) in c13: sys.exit(f"ERROR two chm13_coord BEDs for {s} h{h}")
            c13[(s, h)] = d; src[(s, h)] = k.split("/")[-1]
        else:
            for c, v in d.items():
                if c in asm: sys.exit(f"ERROR contig {c} in two BEDs")
                if c.split("#")[1] != h: sys.exit(f"ERROR {k}: contig {c} in a h{h} BED")
                asm[c] = v; src[c] = k.split("/")[-1]
            src.setdefault((s, h, "asm"), k.split("/")[-1])
        if n % 50 == 0 or n == len(jobs): log(f"read {n}/{len(jobs)} BEDs (last {k.split('/')[-1]}: h{h}, {nl} lines, {sum(map(len, d.values()))} on flank contigs)")
log(f"asm_coord BEDs for {sum(1 for x in src if len(x) == 3)} haplotypes, chm13_coord BEDs for {len(c13)} haplotypes")

with open(f"{a.out}.flanks.tsv", "w") as o:
    o.write("flank\tarm\tphr\tbed\tcovered_bp\tfrac\tmin_conf\n")
    for r in flanks:
        k = src.get((r["sample"], r["hap"], "asm"))
        if k is None: o.write(f"{r['name']}\t{r['arm']}\t{int(r['phr'])}\tNA\tNA\tNA\tNA\n"); continue
        cv, low = covered(asm.get(r["contig"], []), r["start"], r["end"])
        r.update(frac=cv / (r["end"] - r["start"]), low=low)
        o.write(f"{r['name']}\t{r['arm']}\t{int(r['phr'])}\t{k}\t{cv}\t{r['frac']:.6f}\t{'NA' if low is None else low}\n")
with open(f"{a.out}.chm13.tsv", "w") as o:
    o.write("haplotype\tchm13_flank\tarm\tcovered_bp\tfrac\n")
    cf = []
    for s, h in haps:
        if (s, h) not in c13: continue
        for r in chm13:
            cv, _ = covered(c13[(s, h)].get(r["contig"].split("#")[2], []), r["start"], r["end"])
            cf.append((f"{s}#{h}", r, cv / (r["end"] - r["start"]))); o.write(f"{s}#{h}\t{r['name']}\t{r['arm']}\t{cv}\t{cf[-1][2]:.6f}\n")

def q(v, p): v = sorted(v); return v[min(len(v) - 1, int(p * (len(v) - 1) + 0.5))]
for lab, sub in (("all flanks", [r for r in flanks if "frac" in r]), ("flanks with a PHR", [r for r in flanks if "frac" in r and r["phr"]])):
    fr = [r["frac"] for r in sub]; lo = [r["low"] for r in sub if r["low"] is not None]
    print(f"{a.release} asm_coord, {lab}: n {len(sub)}; covered fraction min {min(fr):.4f} p1 {q(fr, .01):.4f} p5 {q(fr, .05):.4f} median {statistics.median(fr):.4f} max {max(fr):.4f}; "
          f"flanks with 0 coverage {sum(x == 0 for x in fr)}, < 0.83 {sum(x < 0.83 for x in fr)}; lowest confidence min {min(lo)} p1 {q(lo, .01)} median {statistics.median(lo)} max {max(lo)}")
    arm_low = defaultdict(list)
    for r in sub:
        if r["low"] is not None: arm_low[r["arm"]].append(r["low"])
    print(f"  arms by median lowest confidence (5 lowest): {sorted((statistics.median(v), k) for k, v in arm_low.items())[:5]}")
    print(f"  arms by minimum lowest confidence (5 lowest): {sorted((min(v), k) for k, v in arm_low.items())[:5]}")
arm_cov = defaultdict(list)
for r in flanks:
    if "frac" in r: arm_cov[r["arm"]].append(r["frac"])
nocall = sorted(k for k, v in arm_cov.items() if max(v) == 0)
called = [r for r in flanks if "frac" in r and r["arm"] not in nocall]
fr = [r["frac"] for r in called]; lo = [r["low"] for r in called if r["low"] is not None]
print(f"arms without any call: {len(nocall)} {nocall} ({sum(len(arm_cov[k]) for k in nocall)} flanks)")
print(f"other {len(arm_cov) - len(nocall)} arms: {len(fr)} flanks, covered fraction median {statistics.median(fr):.4f}, 0 coverage {sum(x == 0 for x in fr)}, "
      f">= 0.83 {sum(x >= 0.83 for x in fr)}; flanks with a call {len(lo)}, lowest confidence >= 885 in {sum(x >= 885 for x in lo)} ({sum(x >= 885 for x in lo) / len(lo):.4f})")
print("  per-arm median covered fraction: " + ", ".join(f"{k} {statistics.median(v):.3f}" for k, v in sorted(arm_cov.items(), key=lambda kv: statistics.median(kv[1])) if k not in nocall))
fr = [x[2] for x in cf if x[1]["arm"] not in nocall]
print(f"{a.release} chm13_coord on the same arms: {len(fr)} haplotype x CHM13-flank pairs; covered fraction median {statistics.median(fr):.4f} mean {statistics.mean(fr):.4f}")
fr = [x[2] for x in cf]
print(f"{a.release} chm13_coord: {len(fr)} haplotype x CHM13-flank pairs ({len(chm13)} CHM13 flanks); covered fraction median {statistics.median(fr):.4f} mean {statistics.mean(fr):.4f} min {min(fr):.4f} max {max(fr):.4f}")
per_h = defaultdict(list)
for h, r, f in cf: per_h[h].append(f)
hm = [statistics.mean(v) for v in per_h.values()]
print(f"  per-haplotype mean over CHM13 flanks: median {statistics.median(hm):.4f} min {min(hm):.4f} max {max(hm):.4f}")
log("done")
