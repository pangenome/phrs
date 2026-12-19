#!/usr/bin/env python3
"""Do single long reads span each of the 51 pedigree runs (Extended Data Fig. 6), on the transmitted and on the donor side?
For each of the 102 v1.3.2 intervals (own_pedigree_runs.runs.tsv: query and donor of every run) we lift both ends to v1.3.1 with
the release chain (v1.3.1 -> v1.3.2, read backwards), because the long-read CRAMs (longmap/, winnowmap 2.03 to longref/<person>.dip.fa)
are aligned to v1.3.1, and we count the v1.3.1 -> v1.3.2 insertions and deletions inside the interval (bases outside chain blocks on either side; substitutions
lie inside chain blocks and are counted from the release VCF by scripts/ci/pedigree_runs_vcf.py).
Then, in every CRAM of the person who carries the interval (HiFi and ONT data sets), primary alignments only (-F 0x904):
  span0 / span5k: reads whose alignment covers the whole interval / the interval plus 5 kb on each side; also at MAPQ >= 20;
  min_depth / min_depth_q20: smallest primary depth at any base of the interval (samtools depth -a), all MAPQ / MAPQ >= 20.
usage: runs_read_span.py RUNS_TSV WASHU_DIR SAMTOOLS > runs_read_span.tsv   (log on stderr)"""
import collections, csv, glob, os, subprocess, sys, time
runs, D, ST = sys.argv[1:4]
log = lambda m: print(f"{time.strftime('%Y-%m-%d %H:%M:%S %Z')} {m}", file=sys.stderr, flush=True)
def chains(person, hap):
    out = {}; f = f"{D}/release_v1.3.2/chain/{person}.hap{hap}.v1.3.1_to_v1.3.2.chain"; cur = None
    for l in open(f):
        p = l.split()
        if not p: continue
        if p[0] == "chain":
            assert p[4] == p[9] == "+", l; cur = out.setdefault(p[7], {"t": p[2], "blocks": []}); t, q = int(p[5]), int(p[10])
        else:
            n = int(p[0]); cur["blocks"].append((q, t, n)); t += n; q += n
            if len(p) == 3: t += int(p[1]); q += int(p[2])
    log(f"chain {f}: {len(out)} sequences"); return out
def lift(ch, name, a, b):  # v1.3.2 [a, b) -> v1.3.1 [ta, tb), and bases of the interval outside blocks
    c = ch[name]; bl = c["blocks"]; inb = 0; ta = tb = None
    for q, t, n in bl:
        lo, hi = max(a, q), min(b, q + n)
        if lo < hi: inb += hi - lo
        if q <= a < q + n: ta = t + a - q
        if q < b <= q + n: tb = t + b - q
    if ta is None or tb is None: sys.exit(f"ERROR {name}:{a}-{b} end outside chain blocks")
    return c["t"], ta, tb, (b - a) - inb
def sh(cmd): return subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
rows = list(csv.DictReader(open(runs), delimiter="\t")); log(f"{len(rows)} runs from {runs}, washu {D}, samtools {ST}")
CH = {}; out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
out.writerow(["run_id", "role", "region_v132", "region_v131", "len", "bp_changed_v131_v132", "dataset", "span0", "span5k", "span0_q20", "span5k_q20", "min_depth", "min_depth_q20", "median_depth"])
for r in rows:
    for role in ("query", "donor"):
        name, ab = r[role].rsplit(":", 1); a, b = map(int, ab.split("-")); person, hap = name.split("#")[:2]
        if (person, hap) not in CH: CH[person, hap] = chains(person, hap)
        tn, ta, tb, dif = lift(CH[person, hap], name, a, b)
        crams = sorted(glob.glob(f"{D}/longmap/{person}.*.cram")); ref = f"{D}/longref/{person}.dip.fa"
        if not crams: sys.exit(f"ERROR no CRAM for {person}")
        for cr in crams:
            ds = os.path.basename(cr)[len(person) + 1:-5]; reg = f"{tn}:{max(1, ta - 5000 + 1)}-{tb + 5000}"
            al = [l.split("\t") for l in sh([ST, "view", "-F", "0x904", "-T", ref, cr, reg]).splitlines()]
            def end(f):  # alignment end from CIGAR (reference-consuming ops)
                n = e = 0
                for ch in f[5]:
                    if ch.isdigit(): n = n * 10 + int(ch)
                    else:
                        if ch in "MDN=X": e += n
                        n = 0
                return int(f[3]) - 1 + e
            sp = lambda m, q: sum(int(f[4]) >= q and int(f[3]) - 1 <= ta - m and end(f) >= tb + m for f in al)
            dep = lambda q: [int(l.split("\t")[2]) for l in sh([ST, "depth", "-a", "-Q", str(q), "-G", "0x904", "--reference", ref, "-r", f"{tn}:{ta + 1}-{tb}", cr]).splitlines()]
            d0, d20 = dep(0), dep(20)
            if len(d0) != tb - ta: sys.exit(f"ERROR depth rows {len(d0)} != {tb - ta} for {cr} {tn}:{ta + 1}-{tb}")
            out.writerow([r["run_id"], role, r[role], f"{tn}:{ta}-{tb}", b - a, dif, ds, sp(0, 0), sp(5000, 0), sp(0, 20), sp(5000, 20), min(d0), min(d20), sorted(d0)[len(d0) // 2]])
            sys.stdout.flush()
        log(f"{r['run_id']} {role} {r[role]} -> {tn}:{ta}-{tb} ({dif} bp changed), {len(crams)} CRAMs done")
log("done")
