#!/usr/bin/env python3
"""Illumina read counts at every difference put back to the released allele (same contexts as revert_read_counts.py).

usage: revert_short_counts.py contexts SAMTOOLS D REVERTS_TSV [...] > CONTEXTS_TSV   (released and corrected context per site)
       revert_short_counts.py patterns CONTEXTS_TSV SAMPLE > PATTERNS                 (both contexts, both strands, for grep -F -f)
       revert_short_counts.py count CONTEXTS_TSV SHORT_RUNS_TSV HITS_DIR > OUT_TSV     (HITS_DIR/SRR.hits = reads that matched a pattern)
Context = K released bases before the site + allele + K released bases after it (norm_v131/SM#H.fa.gz), K = 20 or 10 past a run of the
same base next to the site. reverts.tsv: old = corrected bases replaced, new = released bases put back. A read (one mate of a pair,
fastq-dump --split-spot) counts for released / corrected when it holds that context exactly on either strand; both = error.
out: sample, change_id, contig, rel_start, op, kmers_rel, kmers_fin, context_bp, illumina_released, illumina_corrected.
"""
import csv, os, subprocess, sys
def rc(s): return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
def flank(seq, left):  # K bases toward the site, past any run of the base at the site
    s = seq if not left else seq[::-1]; b = s[:1]; r = len(s) - len(s.lstrip(b)) if b else 0; k = max(20, r + 10)
    if k > len(s): sys.exit(f"ERROR flank {len(s)} bp shorter than {k}")
    return s[:k] if not left else s[:k][::-1]
def tsv(f): return list(csv.DictReader(open(f), delimiter="\t"))
mode = sys.argv[1]
if mode == "contexts":
    S, D = sys.argv[2:4]; print("sample\tchange_id\tcontig\trel_start\top\tkmers_rel\tkmers_fin\treleased_ctx\tcorrected_ctx")
    for f in sys.argv[4:]:
        for r in tsv(f):
            sm, c, a, e = r["sample"], r["contig"], int(r["rel_start"]), int(r["rel_end"]); fa = f"{D}/norm_v131/{sm}#{c.split('#')[1]}.fa.gz"
            q = "".join(subprocess.run([S, "faidx", fa, f"{c}:{max(1, a - 199)}-{e + 200}"], capture_output=True, text=True, check=True).stdout.split("\n")[1:]).upper()
            o = a - max(0, a - 200)
            if q[o:o + e - a] != r["new"].upper(): sys.exit(f"ERROR {r['change_id']} {c}:{a}: released bases {q[o:o + e - a]!r} != new {r['new']!r}")
            L, R = flank(q[:o], True), flank(q[o + e - a:], False); rel, cor = L + r["new"].upper() + R, L + r["old"].upper() + R
            if rel in cor or cor in rel: sys.exit(f"ERROR {r['change_id']} {c}:{a}: one context contains the other")
            print("\t".join([sm, r["change_id"], c, str(a), r["op"], r["kmers_rel"], r["kmers_fin"], rel, cor]))
elif mode == "patterns":
    for r in tsv(sys.argv[2]):
        if r["sample"] == sys.argv[3]:
            for x in (r["released_ctx"], r["corrected_ctx"]): print(x); print(rc(x))
elif mode == "count":
    C, RUNS, H = sys.argv[2:5]; runs = {}
    for l in open(RUNS): x = l.rstrip("\n").split("\t"); runs.setdefault(x[1], []).append(x[0])
    print("sample\tchange_id\tcontig\trel_start\top\tkmers_rel\tkmers_fin\tcontext_bp\tillumina_released\tillumina_corrected")
    reads = {}
    for r in tsv(C):
        sm = r["sample"]
        if sm not in reads:
            reads[sm] = []
            for s in runs[sm]:
                f = f"{H}/{s}.hits"
                if not os.path.exists(f): sys.exit(f"ERROR missing {f}")
                n0 = len(reads[sm]); reads[sm] += [l.strip() for l in open(f)]; print(f"{sm} {s}: {len(reads[sm]) - n0} reads matched a pattern", file=sys.stderr)
        P, Q = (r["released_ctx"], rc(r["released_ctx"])), (r["corrected_ctx"], rc(r["corrected_ctx"])); n = [0, 0]
        for x in reads[sm]:
            p, q = any(y in x for y in P), any(y in x for y in Q)
            if p and q: sys.exit(f"ERROR a read holds both contexts at {r['contig']}:{r['rel_start']}")
            if p: n[0] += 1
            elif q: n[1] += 1
        print("\t".join([r[k] for k in ("sample", "change_id", "contig", "rel_start", "op", "kmers_rel", "kmers_fin")] + [str(len(r["released_ctx"]))] + list(map(str, n))), flush=True)
        print(f"{sm} {r['change_id']} {r['contig']}:{r['rel_start']} {r['op']}: Illumina released/corrected {n[0]}/{n[1]}", file=sys.stderr)
else: sys.exit(f"ERROR unknown mode {mode}")
