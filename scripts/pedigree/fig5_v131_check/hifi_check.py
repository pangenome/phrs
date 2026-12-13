#!/usr/bin/env python3
"""What the person's long reads (HiFi or ONT, mapped to the diploid reference) say at the short-read candidates of one haplotype.
usage: hifi_check.py BLOOD.tsv CRAM DIPLOID.fa SAMTOOLS OUT_PREFIX [FLANK=10] [MINQ=1]   (BLOOD = blood_check.py .tsv)
Per candidate and primary read with MAPQ >= MINQ spanning REF +- FLANK bp, compare the read bases between the two window ends (both ends
in aligned bases, CIGAR walk) with the window built with REF (assembly) and with ALT: ref, alt or other. Class: long_hom (>= 5 ref+alt
reads, >= 90% alt), long_ref (>= 5, >= 90% ref), long_mixed (>= 5, neither), long_low (< 5). Comparing whole windows makes a 1 bp
indel inside a homopolymer count the same wherever the aligner put it.
out: OUT_PREFIX.tsv (BLOOD rows + n_ref, n_alt, n_other, long_class), OUT_PREFIX.summary.tsv (blood class x long class per level).
"""
import collections, csv, subprocess, sys, time
B, CR, FA, ST, O = sys.argv[1:6]; FL = int(sys.argv[6]) if len(sys.argv) > 6 else 10; MQ = int(sys.argv[7]) if len(sys.argv) > 7 else 1
def log(m): print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S')}] {m}", file=sys.stderr, flush=True)
rows = list(csv.DictReader(open(B), delimiter="\t")); log(f"{len(rows):,} candidates from {B}; CRAM {CR}; flank {FL}; MAPQ >= {MQ}")
def fetch(c, s, e):  # 0-based [s, e)
    out = subprocess.run([ST, "faidx", FA, f"{c}:{s + 1}-{e}"], capture_output=True, text=True, check=True).stdout.split("\n", 1)[1]
    return out.replace("\n", "").upper()
def qrange(pos, cig, s, e):  # query offsets of reference positions s (first) and e (last), both inside aligned (=, X, M) blocks
    r, q, qs, qe = pos, 0, None, None; num = ""
    for ch in cig:
        if ch.isdigit(): num += ch; continue
        n = int(num); num = ""
        if ch in "M=X":
            if qs is None and r <= s < r + n: qs = q + s - r
            if r <= e < r + n: qe = q + e - r
            r += n; q += n
        elif ch in "IS": q += n
        elif ch in "DN": r += n
    return qs, qe
res = {}; t0 = time.time()
for i, x in enumerate(rows):
    c, p, ref, alt = x["contig"], int(x["pos"]) - 1, x["ref"], x["alt"]
    s, e = p - FL, p + len(ref) + FL; w = fetch(c, s, e)
    if w[FL:FL + len(ref)] != ref.upper(): log(f"ERROR {c}:{p + 1} REF {ref} not in {FA}"); sys.exit(1)
    wr, wa = w, w[:FL] + alt.upper() + w[FL + len(ref):]
    v = subprocess.run([ST, "view", "-F", "0x904", "-q", str(MQ), "-T", FA, CR, f"{c}:{s + 1}-{e}"], capture_output=True, text=True, check=True).stdout
    n = collections.Counter()
    for l in v.splitlines():
        y = l.split("\t", 10); qs, qe = qrange(int(y[3]) - 1, y[5], s, e - 1)
        if qs is None or qe is None: continue
        seq = y[9][qs:qe + 1].upper(); n["ref" if seq == wr else "alt" if seq == wa else "other"] += 1
    t = n["ref"] + n["alt"]
    res[i] = (n["ref"], n["alt"], n["other"], "long_low" if t < 5 else "long_hom" if n["alt"] >= 0.9 * t else "long_ref" if n["ref"] >= 0.9 * t else "long_mixed")
    if (i + 1) % 500 == 0: log(f"{i + 1:,} candidates, {time.time() - t0:.0f} s")
with open(f"{O}.tsv", "w") as f:
    f.write("\t".join(list(rows[0].keys()) + ["n_ref", "n_alt", "n_other", "long_class"]) + "\n")
    for i, x in enumerate(rows): f.write("\t".join(list(x.values()) + [str(v) for v in res[i]]) + "\n")
LV = [("all shared", lambda r: True), ("GQ>=20 in both", lambda r: int(r["GQ_illumina"]) >= 20 and int(r["GQ_element"]) >= 20),
      ("GQ>=20 and DP_ok", lambda r: int(r["GQ_illumina"]) >= 20 and int(r["GQ_element"]) >= 20 and r["DP_ok"] == "1")]
LC = ["long_hom", "long_ref", "long_mixed", "long_low"]
with open(f"{O}.summary.tsv", "w") as f:
    f.write("level\tblood_class\tcandidates\t" + "\t".join(LC) + "\n")
    for nm, ok in LV:
        for bc in ["hom_same", "het_same", "other_call", "ref_block", "no_data", "all"]:
            s = [i for i, r in enumerate(rows) if ok(r) and (bc == "all" or r["blood_class"] == bc)]; k = collections.Counter(res[i][3] for i in s)
            f.write(f"{nm}\t{bc}\t{len(s)}\t" + "\t".join(str(k[c]) for c in LC) + "\n"); log(f"{nm} | blood {bc}: {len(s):,} {dict(k)}")
log(f"wrote {O}.tsv, {O}.summary.tsv")
