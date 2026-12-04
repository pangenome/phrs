#!/usr/bin/env python3
"""Every base difference between the v1.3.1 release and v1.3.1-patch1 of one sample, as VCF on the released coordinates.

usage: patch1_vcf.py SAMTOOLS WFA2_GLOBAL D SAMPLE FINAL_DIR CHANGES_TSV FAMILY_SITES_TSV OUT_PREFIX
Per change (g1_changes_report.py row): release [orig_start - 100, orig_end + 100) and final [final_start - 100, final_end + 100)
aligned end to end (WFA2 gap-affine 2-piece). Events whose release intervals touch or are 1 bp apart are merged into one record.
Records with an insertion or deletion carry the base before as anchor (VCF 4.2); a record at position 0 carries the base after.
INFO: CHANGE (change_id), STEP (G1, end_replace, tip_trim), FAMILY (family_sites.py call_same_chr of the differences in the record,
comma list). out: OUT_PREFIX.hap1.vcf, OUT_PREFIX.hap2.vcf (haploid, one per haplotype, sorted); log on stderr.
"""
import collections, csv, os, re, subprocess, sys, tempfile
S, WF, D, SM, FD, CH, FS, OUT = sys.argv[1:9]; F = 100
def log(m): print(m, file=sys.stderr, flush=True)
def run(c): return subprocess.run(c, capture_output=True, text=True, check=True).stdout
def contig(fa, c): return "".join(run([S, "faidx", fa, c]).split("\n")[1:]).upper()
fam = collections.defaultdict(list)
for r in csv.DictReader(open(FS), delimiter="\t"): fam[r["contig"]].append((int(r["rel_start"]), r["call_same_chr"]))
rows = list(csv.DictReader(open(CH), delimiter="\t")); W = tempfile.mkdtemp(dir=os.environ.get("TMPDIR")); recs = collections.defaultdict(list); cache = {}
log(f"{SM}: {len(rows)} changes, final {FD}")
for r in rows:
    c, h = r["contig"], int(r["haplotype"])
    if (c, "r") not in cache: cache.clear(); cache[(c, "r")] = contig(f"{D}/norm_v131/{SM}#{h}.fa.gz", c); cache[(c, "f")] = contig(f"{FD}/{SM}#{h}.fa.gz", c)
    R, Q = cache[(c, "r")], cache[(c, "f")]; o0, o1, f0, f1 = (int(r[k]) for k in ("orig_start", "orig_end", "final_start", "final_end"))
    ro, fo = max(0, o0 - F), max(0, f0 - F); rs, fs = R[ro:min(len(R), o1 + F)], Q[fo:min(len(Q), f1 + F)]
    open(f"{W}/t.fa", "w").write(f">t\n{rs}\n"); open(f"{W}/q.fa", "w").write(f">q\n{fs}\n")
    t = q = 0; ev = []
    for k, op in re.findall(r"(\d+)([=XID])", run([WF, f"{W}/q.fa", f"{W}/t.fa"]).split("\t")[1]):
        k = int(k)
        if op == "=": t += k; q += k; continue
        e = [t, t + (k if op != "I" else 0), q, q + (k if op != "D" else 0)]; t, q = e[1], e[3]
        if ev and e[0] <= ev[-1][1] + 1: ev[-1][1], ev[-1][3] = e[1], e[3]
        else: ev.append(e)
    if (t, q) != (len(rs), len(fs)): sys.exit(f"ERROR {r['change_id']}: CIGAR walks to {t},{q}, lengths {len(rs)},{len(fs)}")
    if not ev: sys.exit(f"ERROR {r['change_id']}: no difference")
    for a, b, x, y in ev:
        A, B, X, Y = ro + a, ro + b, fo + x, fo + y; ref, alt = R[A:B], Q[X:Y]
        if len(ref) != len(alt) or not ref:
            if A > 0: A, ref, alt = A - 1, R[A - 1] + ref, R[A - 1] + alt
            else: ref, alt = ref + R[B], alt + R[B]
        fc = [v for p, v in fam[c] if ro + a <= p <= ro + b]
        recs[h].append((c, A, ref, alt, r["change_id"], r["step"], ",".join(fc) or "NA"))
    log(f"{r['change_id']} {c}:{o0}-{o1}: {len(ev)} records")
for h in (1, 2):
    L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(f"{D}/norm_v131/{SM}#{h}.fa.gz.fai")}; order = list(L)
    with open(f"{OUT}.hap{h}.vcf", "w") as o:
        o.write("##fileformat=VCFv4.2\n##source=patch1_vcf.py (v1.3.1 -> v1.3.1-patch1)\n" + "".join(f"##contig=<ID={c},length={n}>\n" for c, n in L.items())
                + '##INFO=<ID=CHANGE,Number=1,Type=String,Description="change_id of the correction">\n##INFO=<ID=STEP,Number=1,Type=String,Description="G1, end_replace or tip_trim">\n'
                + '##INFO=<ID=FAMILY,Number=.,Type=String,Description="relatives check per difference: corrected, released, both, neither">\n'
                + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n' + f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{SM}_hap{h}\n")
        for c, A, ref, alt, cid, st, fc in sorted(recs[h], key=lambda x: (order.index(x[0]), x[1])):
            o.write(f"{c}\t{A + 1}\t.\t{ref}\t{alt}\t.\tPASS\tCHANGE={cid};STEP={st};FAMILY={fc}\tGT\t1\n")
    log(f"hap{h}: {len(recs[h])} records -> {OUT}.hap{h}.vcf")
for f in os.listdir(W): os.remove(f"{W}/{f}")
os.rmdir(W)
