#!/usr/bin/env python3
"""Per reverted difference: how many of the person's HiFi and ONT reads carry the released and how many the corrected allele.

usage: revert_read_counts.py SAMTOOLS D REVERTS_TSV [REVERTS_TSV ...] > OUT_TSV   (run in D = washu_v131; log on stderr)
REVERTS_TSV: revert_list.py output (sample, change_id, contig, rel_start, rel_end, op, kmers_rel, kmers_fin, old = the corrected bases
that revert_apply.py replaced, new = the released bases it put back; released coordinates of norm_v131). Context = K bases of the released sequence (norm_v131/SM#H.fa.gz) before the site + allele + K released bases
after it, K = 20, or more so that each flank reaches 10 bases past a run of the same base next to the site. The flanks are released on
purpose: each site is tested alone, whatever its neighbours carry in patch1. The released allele read from the FASTA must equal `new`. Reads: primary records (-F 0x900) of the whole-genome alignments to the released v1.3.1 diploid
(hifi/bam/SRR*.SM.v131.bam, ont_full/SRR*.SM.v131.cram) over the site; a read counts for released / corrected when its SEQ (or the reverse
complement) holds that context exactly, both (should not happen), or neither (read errors or the read ends inside the context).
out: one row per difference: sample, change_id, contig, rel_start, op, kmers_rel, kmers_fin, context_bp, hifi_released, hifi_corrected,
hifi_neither, ont_released, ont_corrected, ont_neither.
"""
import csv, glob, subprocess, sys
S, D = sys.argv[1:3]
def run(c): return subprocess.run(c, capture_output=True, text=True, check=True).stdout
def rc(s): return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
def flank(seq, left):  # K bases toward the site, past any run of the base at the site
    s = seq.upper() if not left else seq.upper()[::-1]; b = s[:1]; r = len(s) - len(s.lstrip(b)) if b else 0; k = max(20, r + 10)
    if k > len(s): sys.exit(f"ERROR flank {len(s)} bp shorter than {k}")
    return s[:k] if not left else s[:k][::-1]
print("sample\tchange_id\tcontig\trel_start\top\tkmers_rel\tkmers_fin\tcontext_bp\thifi_released\thifi_corrected\thifi_neither\tont_released\tont_corrected\tont_neither")
for f in sys.argv[3:]:
    for r in csv.DictReader(open(f), delimiter="\t"):
        sm, c, a, e = r["sample"], r["contig"], int(r["rel_start"]), int(r["rel_end"])
        fa = f"{D}/norm_v131/{sm}#{c.split('#')[1]}.fa.gz"; q = "".join(run([S, "faidx", fa, f"{c}:{max(1, a - 199)}-{e + 200}"]).split("\n")[1:]).upper()
        o = a - max(0, a - 200)
        if q[o:o + e - a] != r["new"].upper(): sys.exit(f"ERROR {r['change_id']} {c}:{a}: released bases {q[o:o + e - a]!r} != new {r['new']!r}")
        L, R = flank(q[:o], True), flank(q[o + e - a:], False); old, new = L + r["new"].upper() + R, L + r["old"].upper() + R  # old = released context, new = corrected
        if old in new or new in old: sys.exit(f"ERROR {r['change_id']} {c}:{a}: one context contains the other")
        out = []
        for t, pat in (("hifi", f"{D}/hifi/bam/SRR*.{sm}.v131.bam"), ("ont", f"{D}/ont_full/SRR*.{sm}.v131.cram")):
            fs = sorted(glob.glob(pat))
            if not fs: sys.exit(f"ERROR no {t} alignments {pat}")
            seqs = {}
            for b in fs:
                for l in run([S, "view", "-F", "0x900"] + (["-T", f"{D}/cram_refs/norm_v131.{sm}.fa.gz"] if b.endswith(".cram") else []) + [b, f"{c}:{max(1, a - len(L))}-{e + len(R)}"]).splitlines():
                    x = l.split("\t")
                    if x[9] != "*": seqs.setdefault(x[0], x[9].upper())
            n = [0, 0, 0]
            for s in seqs.values():
                ho, hn = old in s or rc(old) in s, new in s or rc(new) in s
                if ho and hn: sys.exit(f"ERROR a read holds both contexts at {c}:{a}")
                n[0 if ho else 1 if hn else 2] += 1
            out += n
        print("\t".join(map(str, [sm, r["change_id"], c, a, r["op"], r["kmers_rel"], r["kmers_fin"], len(old)] + out)), flush=True)
        print(f"{sm} {r['change_id']} {c}:{a} {r['op']}: HiFi released/corrected/neither {out[0]}/{out[1]}/{out[2]}, ONT {out[3]}/{out[4]}/{out[5]}", file=sys.stderr)
